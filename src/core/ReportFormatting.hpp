#pragma once

#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>

namespace fem::report {

// A failed stream buffer expansion must never yield a partial JSON number,
// digest or command line in an otherwise successful report.
inline std::ostringstream checkedStream() {
    std::ostringstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    return out;
}

inline std::string precise(double value) {
    auto out = checkedStream();
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
    return out.str();
}

}  // namespace fem::report
