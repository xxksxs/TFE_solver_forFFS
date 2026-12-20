#pragma once
#include "bpfem/core/AlpsAdaptivity.hpp"
#include "bpfem/sweep/alps/BlockLanczos.hpp"

namespace fem::fastsweep {
class AlpsBandSelector {
public:
    using Ratios = std::function<std::vector<double>(double)>;
    AlpsBandSelector(std::vector<double> grid, std::size_t ports, double tolerance, Ratios ratios, bool responseGuard = false);
    // Start an independent pencil. buildBlockLanczos calls this before its first solve.
    void beginBuild();
    bool inspect(BlockLanczosResult& out, const AlpsBlock& h, const AlpsMultiply& a0,
                 const AlpsMultiply& a1, const BlockLanczosOptions& options);
    bool checkPreflight(std::size_t index, const AlpsVector& values);
    bool checkOnline(std::size_t index, const AlpsVector& values);
    AlpsBlock backupPrefix(const AlpsBlock& candidate);
    void rejectCompression(const std::string& reason);
    AlpsBandReport report;
private:
    double compareResponse(std::size_t index, const AlpsVector& values, bool preflight);
    AlpsVector response(const AlpsBlock& h, const AlpsBlock& q, double center,
                        const AlpsBlock& directions) const;
    std::vector<double> grid_;
    std::size_t ports_;
    Ratios ratios_;
    AlpsVector previous_, roots_;
    AlpsBlock saved_;
    int stableSteps_ = 0;
};
}
