#pragma once

#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>

namespace fem::report {

inline std::string precise(double value) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
    return out.str();
}

}  // namespace fem::report
