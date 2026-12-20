#include "bpfem/core/Types.hpp"

#include <algorithm>
#include <stdexcept>

namespace fem {

std::unordered_map<int, std::size_t> Mesh::pointIndex() const {
    std::unordered_map<int, std::size_t> index;
    index.reserve(pointIds.size());
    for (std::size_t i = 0; i < pointIds.size(); ++i) {
        index[pointIds[i]] = i;
    }
    return index;
}

SParameterMatrixPoint SParameterMatrixPoint::zeros(double frequencyHz, std::size_t ports) {
    SParameterMatrixPoint point{frequencyHz, {}};
    if (ports == 0 || ports > point.values.max_size() / ports) {
        throw std::length_error("Invalid S-matrix port count");
    }
    point.values.resize(ports * ports);
    return point;
}

void SParameterMatrixPoint::setColumn(std::size_t incident, const std::vector<std::complex<double>>& column) {
    const auto ports = column.size();
    if (!ports || ports > values.max_size() / ports || values.size() != ports * ports) {
        throw std::invalid_argument("S-matrix incident column size mismatch");
    }
    if (incident >= ports) throw std::out_of_range("S-matrix incident column outside port range");
    if (&column != &values) std::copy(column.begin(), column.end(), values.data() + incident * ports);
}

}  // namespace fem
