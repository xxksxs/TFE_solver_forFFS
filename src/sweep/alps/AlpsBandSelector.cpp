#include "bpfem/sweep/alps/AlpsBandSelector.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fem::fastsweep {
namespace {
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
double distance(const AlpsVector& x, const AlpsVector& y) {
    if (x.empty() || x.size()!=y.size()) return missing;
    double d=0.;
    for (std::size_t i=0; i<x.size(); ++i) {
        const double e=std::abs(x[i]-y[i]);
        if (!std::isfinite(e)) return missing;
        d=std::max(d,e);
    }
    return d;
}
}

AlpsBandSelector::AlpsBandSelector(std::vector<double> grid, std::size_t ports, double tolerance, Ratios ratios, bool responseGuard)
    : grid_(std::move(grid)), ports_(ports), ratios_(std::move(ratios)) {
    if (ports==0 || grid_.empty() || !ratios_ || !(tolerance>0.) || !std::isfinite(tolerance))
        throw std::invalid_argument("Invalid ALPS band selection controls");
    report.sTolerance=tolerance;
    report.responseGuard=responseGuard;
    report.onlineError=missing;
}

// Q^T A0 Q=I, H=Q^T A1 Q. The trace transformation preserves the volume
// field. Only k^2 and the diagonal power loads change. An empty C here
// denotes the identity on the full nonempty prefix, never an empty ROM.
AlpsVector AlpsBandSelector::response(const AlpsBlock& h, const AlpsBlock& q, double center,
                                       const AlpsBlock& c) const {
    const auto m=q.size(), n=c.empty()?m:c.size();
    AlpsVector gram(n*n), mass(n*n);
    AlpsBlock trace(ports_, AlpsVector(n));
    for (std::size_t j=0;j<n;++j) {
        if (c.empty()) {
            gram[j*n+j]=1.;
            for (std::size_t i=0;i<n;++i) mass[i*n+j]=h[i][j];
            for (std::size_t p=0;p<ports_;++p) trace[p][j]=q[j][q[j].size()-ports_+p];
        } else {
            AlpsVector hc(m);
            for (std::size_t i=0;i<m;++i) {
                hc[i]=bilinear(h[i],c[j]);
                for (std::size_t p=0;p<ports_;++p)
                    trace[p][j]+=q[i][q[i].size()-ports_+p]*c[j][i];
            }
            for (std::size_t i=0;i<n;++i) {
                gram[i*n+j]=bilinear(c[i],c[j]);
                mass[i*n+j]=bilinear(c[i],hc);
            }
        }
    }
    AlpsVector s;
    for (double f:grid_) {
        const auto r=ratios_(f);
        if (r.size()!=ports_) throw std::invalid_argument("ALPS band selection requires one mode per port");
        const Complex load(0.,2.*pi*mu0);
        auto a=gram;
        auto rhs=trace;
        const double delta=.5*((f/center)*(f/center)-1.);
        for (std::size_t k=0;k<a.size();++k) a[k]-=delta*mass[k];
        for (std::size_t p=0;p<ports_;++p) {
            const auto factor=load*(f*r[p]*r[p]-center);
            for (std::size_t i=0;i<n;++i) {
                rhs[p][i]*=2.*f*load*r[p];
                for (std::size_t j=0;j<n;++j) a[i*n+j]+=factor*trace[p][i]*trace[p][j];
            }
        }
        if (!denseSolveBatch(a,rhs,static_cast<int>(n))) return {};
        for (std::size_t j=0;j<ports_;++j)
            for (std::size_t i=0;i<ports_;++i)
                s.push_back(r[i]*bilinear(trace[i],rhs[j])-(i==j?1.:0.));
    }
    return s;
}

bool AlpsBandSelector::checkOnline(std::size_t index, const AlpsVector& values) {
    if (previous_.empty() && !report.accepted) return true;
    const auto k=index*ports_*ports_;
    if (values.size()!=ports_*ports_ || k+values.size()>previous_.size())
        throw std::runtime_error("ALPS online verification shape mismatch");
    if (!index) report.onlineError=0.;
    for (std::size_t i=0;i<values.size();++i) {
        const double e=std::abs(values[i]-previous_[k+i]);
        if (!std::isfinite(e)) throw std::runtime_error("Invalid ALPS online comparison");
        report.onlineError=std::max(report.onlineError,e);
    }
    return !report.accepted || report.onlineError<=report.sTolerance;
}

// Defer copying the shared background until the large sparse factors are freed.
AlpsBlock AlpsBandSelector::backupPrefix(const AlpsBlock& candidate) {
    if (!report.accepted || saved_.size()!=static_cast<std::size_t>(report.history.back().size))
        throw std::logic_error("Missing original Lanczos prefix");
    for (int j=0; j<report.background; ++j)
        saved_.at(j)=candidate.at(report.eigenCount+j);
    return std::move(saved_);
}

void AlpsBandSelector::rejectCompression(const std::string& reason) {
    report.accepted=false;
    report.status=reason;
    report.eigenCount=report.background=0;
    for (auto& p:report.pairs) p.selected=false;
}

#ifdef BPFEM_USE_MKL
bool AlpsBandSelector::inspect(BlockLanczosResult& out, const AlpsBlock& h, const AlpsMultiply& a0,
                                const AlpsMultiply& a1, const BlockLanczosOptions& opt) {
    auto& q=out.basis;
    const int n=static_cast<int>(h.size());
    if (!n || q.size()!=h.size() || q.front().size()<ports_)
        throw std::invalid_argument("ALPS invalid band projection dimension");
    report.pairs.clear();
    report.selectionError=missing;
    out.residuals.clear();
    out.frequenciesHz.clear();
    out.converged=0;
    std::vector<MKL_Complex16> a(h.size()*h.size()), eig(n), z(a.size());
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) a[i*n+j]={h[i][j].real(),h[i][j].imag()};
    if (LAPACKE_zgeev(LAPACK_ROW_MAJOR,'N','V',n,a.data(),n,eig.data(),nullptr,n,z.data(),n))
        throw std::runtime_error("ALPS adaptive projected eigensolve failed");
    // Sort the complete positive branch, preserving multiplicity and
    // original eigenvector indices. Never stop on an isolated outside pole.
    std::vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    AlpsVector freq(n), lambda(n);
    for (int i=0;i<n;++i) {
        lambda[i]={eig[i].real,eig[i].imag};
        if (lambda[i]!=Complex{}) freq[i]=opt.expansionHz*std::sqrt(1.+2./lambda[i]);
        if (!std::isfinite(std::abs(freq[i]))) freq[i]={};
    }
    std::sort(order.begin(),order.end(),[&](int i,int j){
        return freq[i].real()==freq[j].real()?freq[i].imag()<freq[j].imag():freq[i].real()<freq[j].real();
    });
    AlpsVector roots;
    bool outside=false;
    report.edgeOverlapCount=0;
    const double margin=64.*std::numeric_limits<double>::epsilon()*opt.upperHz;
    for (int j:order) {
        const auto f=freq[j];
        const bool inside=f.real()>=opt.lowerHz-margin && f.real()<=opt.upperHz+margin;
        if (inside) roots.push_back(f);
        else if (f.real()>margin) {
            if (f.real()+std::abs(f.imag())<opt.lowerHz-margin ||
                f.real()-std::abs(f.imag())>opt.upperHz+margin) outside=true;
            else ++report.edgeOverlapCount; // tail is accounted for by the S check
        }
        report.pairs.push_back({f==Complex{}?missing:f.real(), f==Complex{}?missing:f.imag(),
            lambda[j].real(),lambda[j].imag(),missing,inside,false});
    }
    const bool stable=distance(roots,roots_)<=1.e-5*opt.expansionHz;
    roots_=roots;
    auto full=response(h,q,opt.expansionHz,{});
    const double change=distance(full,previous_);
    previous_=std::move(full);
    stableSteps_=(change<=report.sTolerance && stable)?stableSteps_+1:0;
    report.history.push_back({out.steps,n,static_cast<int>(roots.size()),change,stable});
    if (roots.empty()) report.status="no_in_band_root";
    else if (!outside) report.status="no_outside_evidence";
    else if (previous_.empty()) report.status="singular_prefix";
    else if (!stable) report.status="unstable_spectrum";
    else if (stableSteps_<2) report.status="insufficient_stable_steps";
    else report.status="checking_ritz";
    const bool ready=report.status=="checking_ritz";
    // At the cap report the true residuals of in-band pairs even on fallback.
    if (!ready && out.steps<opt.maxSteps) return false;
    AlpsBlock directions, retained;
    for (int k=0;k<n;++k) {
        auto& pair=report.pairs[k];
        if (!pair.inBand) continue;
        const int j=order[k];
        AlpsVector u(q.front().size()), v(n);
        for (int i=0;i<n;++i) {
            v[i]={z[i*n+j].real,z[i*n+j].imag};
            vectors::accumulate<false>(u,v[i],q[i]);
        }
        auto residual=a1(u);
        const auto au=a0(u);
        const double scale=norm2(residual)+std::abs(lambda[j])*norm2(au);
        vectors::accumulate<false>(residual,-lambda[j],au);
        pair.residual=scale>0.?norm2(residual)/scale:missing;
        out.frequenciesHz.push_back(pair.real);
        out.residuals.push_back(pair.residual);
        if (pair.residual<=1.e-8) ++out.converged;
        else if (!report.responseGuard || !std::isfinite(pair.residual)) continue;
        if (ready) {
            retained.push_back(std::move(u));
            directions.push_back(std::move(v));
        }
    }
    if (!ready) return false;
    if (retained.size()!=roots.size()) {
        report.status="unresolved_in_band";
        return false;
    }

    // Keep every certified mode. Add complete background blocks, testing
    // each smaller span against the full prefix over all N^2 channels.
    AlpsBlock check;
    auto independent=[&](AlpsVector x) {
        const auto len=vectors::modifiedGramSchmidt(x,check);
        if (!(len>opt.dropTolerance)) return false;
        for (auto& e:x) e/=len;
        check.push_back(std::move(x));
        return true;
    };
    report.status="dependent_modes";
    for (const auto& v:directions) if (!independent(v)) return false;
    std::size_t prefix=0;
    report.status="no_smaller_accurate_span";
    for (int width:out.retainedBlockWidths) {
        if (directions.size()+width>=q.size()) break;
        for (int i=0;i<width;++i) {
            AlpsVector e(n);
            e[prefix++]=1.;
            if (!independent(e)) return false;
            directions.push_back(std::move(e));
        }
        report.selectionError=distance(previous_,response(h,q,opt.expansionHz,directions));
        if (!(report.selectionError<=report.sTolerance)) continue;
        report.accepted=true;
        report.status=out.converged==static_cast<int>(roots.size())?"selected":"response_only";
        report.eigenCount=static_cast<int>(retained.size());
        report.background=static_cast<int>(prefix);
        for (auto& pair:report.pairs) pair.selected=pair.inBand;
        for (std::size_t i=0;i<prefix;++i) retained.push_back(std::move(q[i]));
        saved_=std::move(q);
        q=std::move(retained);
        return true;
    }
    return false;
}
#endif
}  // namespace fem::fastsweep
