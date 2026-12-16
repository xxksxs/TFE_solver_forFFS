#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fem/PortModeSolver.hpp"

#include <complex>
#include <vector>

namespace fem {

class ResultExtractor {
public:
    ResultExtractor(const ProjectDefinition& project, const PortModeSolver& portModeSolver);

    // Single-column S11/S21 output requires one incident source on the first port.
    static void validatePortExcitation(const ProjectDefinition& project);
    void validateMatrixPorts(const std::vector<double>& frequencies, bool allowEvanescentTfe = false) const;

    std::vector<std::complex<double>> extractMatrixColumn(
        double frequencyHz, std::size_t incidentPort,
        const std::vector<std::complex<double>>& edgeDofs) const;
    std::vector<std::complex<double>> extractMatrixColumnFromProjections(
        double frequencyHz, std::size_t incidentPort,
        const std::vector<std::complex<double>>& projections) const;

    SParameterPoint extract(double frequencyHz, const std::vector<std::complex<double>>& edgeDofs) const;
    // Raw overlaps with the dominant input and output modes, before power normalization.
    SParameterPoint extractFromPortProjections(double frequencyHz,
                                               std::complex<double> inputProjection,
                                               std::complex<double> outputProjection) const;

    // ROMs can use a selected virtual mode and check cutoff before evaluating their model.
    SParameterPoint extractFromPortProjections(double frequencyHz,
                                               std::complex<double> inputProjection,
                                               std::complex<double> outputProjection,
                                               double inputNormalization, double outputNormalization) const;
    std::complex<double> portProjection(const std::vector<std::complex<double>>& edgeDofs, int faceId) const;

private:
    const ProjectDefinition& project_;
    const PortModeSolver& portModeSolver_;
};

}  // namespace fem
