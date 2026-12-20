#include "bpfem/sweep/alps/PortFit.hpp"
#include "bpfem/core/Constants.hpp"
#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fem::sweep::alps {
double PortFit::condition(double low, double high, int degree) {
#ifndef BPFEM_USE_MKL
    (void)low; (void)high; (void)degree;
    throw std::runtime_error("ALPS port condition requires oneMKL");
#else
    if (!(high > low && low > 0. && std::isfinite(high)) || degree < 3 || degree > 63)
        throw std::invalid_argument("Invalid ALPS port interval or degree");
    // Specification step 2 prints nodes and powers 0..n+1, while the
    // actual field polynomial ends at n. Use ds=(f-f0)/f0, not the
    // unit Chebyshev variable, for the power-basis SVD.
    const int size = degree + 2;
    const double radius = (high-low)/(high+low);
    Scales v(static_cast<std::size_t>(size) * size), sigma(size), superb(size-1);
    for (int j=0; j<size; ++j) {
        const double ds = radius*std::cos(pi*j/(size-1));
        double power = 1.;
        for (int k=0; k<size; ++k, power*=ds) v[j*size+k] = power;
    }
    if (LAPACKE_dgesvd(LAPACK_ROW_MAJOR,'N','N',size,size,v.data(),size,sigma.data(),
                       nullptr,1,nullptr,1,superb.data()) != 0)
        throw std::runtime_error("ALPS port Vandermonde SVD failed");
    return sigma.back() > 0. ? sigma.front()/sigma.back() : std::numeric_limits<double>::infinity();
#endif
}

void PortFit::build(double low, double high, const AlpsAdaptivity& opt, const Sampler& sample) try {
    report = {};
    if (opt.degreeCap < 3 || opt.degreeCap > 63 || !std::isfinite(opt.conditionLimit) ||
        opt.conditionLimit <= 1.) throw std::invalid_argument("Invalid ALPS port fit controls");
    center_ = (low+high)/2.; half_ = (high-low)/2.;
    report.limit = opt.conditionLimit;
    report.stop = "degree_cap";
    for (int n=3; n<=opt.degreeCap; n+=2) {
        const double kappa = condition(low, high, n);
        report.conditions.push_back(kappa);
        if (!(kappa < opt.conditionLimit)) {
            if (!report.degree)
                throw std::runtime_error("ALPS port first_degree_rejected: n=3 cond2=" +
                    std::to_string(kappa) + " limit=" + std::to_string(opt.conditionLimit));
            report.stop = "condition_limit";
            break;
        }
        report.degree = n;
    }
    // DCT-I with endpoint half weights. Drop only the n+1 term.
    const int N = report.degree+1;
    auto& co = report.coefficients;
    for (int j=0; j<=N; ++j) {
        const double theta = pi*j/N;
        const auto s = sample(j==0 ? high : j==N ? low : center_+half_*std::cos(theta));
        if (j==0) co.assign(s.size(), Scales(N));
        if (s.empty() || s.size()!=co.size()) throw std::runtime_error("Inconsistent ALPS TE samples");
        for (std::size_t p=0; p<s.size(); ++p) {
            if (!(s[p]>0.) || !std::isfinite(s[p])) throw std::runtime_error("Invalid TE scale");
            const double weight = (j==0 || j==N ? 1. : 2.)*s[p]/N;
            for (int k=0;k<N;++k) co[p][k]+=weight*(k==0 ? .5 : std::cos(k*theta));
        }
    }
    // Independent off-grid checks. These do not drive the degree selection.
    for (int j=0;j<N;++j) {
        const double f=center_+half_*std::cos(pi*(j+.5)/N);
        auto ref=sample(f), approx=evaluate(f);
        if (ref.size()!=co.size()) throw std::runtime_error("Inconsistent ALPS TE check");
        for (std::size_t p=0;p<ref.size();++p) {
            if (!(ref[p]>0.) || !std::isfinite(ref[p])) throw std::runtime_error("Invalid TE check");
            report.maxRelativeError=std::max(report.maxRelativeError,std::abs(approx[p]/ref[p]-1.));
        }
    }
} catch (...) {
    // Retain the condition trials for diagnosis, but never evaluate a partial DCT.
    report.coefficients.clear();
    throw;
}

PortFit::Scales PortFit::evaluate(double f) const {
    if (report.coefficients.empty() || !std::isfinite(f) ||
        std::abs(f-center_)>half_+16*std::numeric_limits<double>::epsilon()*center_)
        throw std::invalid_argument("ALPS fit outside its band");
    const double x=(f-center_)/half_;
    Scales s;
    for (const auto& c:report.coefficients) {
        double a=0., b=0.;
        for (int k=report.degree;k>0;--k) {
            const double next=2*x*a-b+c[k]; b=a; a=next;
        }
        const double v=c[0]+x*a-b;
        if (!(v>0.) || !std::isfinite(v)) throw std::runtime_error("Nonpositive fitted TE scale");
        s.push_back(v);
    }
    return s;
}
}
