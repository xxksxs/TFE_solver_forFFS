#pragma once

#include <cstdlib>
#include <memory>
#include <string>

namespace fem::detail {

// Own the unmodified text independently of the process environment. The report
// schema uses an empty string for both absent and explicitly empty variables.
inline std::string environmentValue(const char* name) {
#ifdef _MSC_VER
    char* text = nullptr;
    const auto status = _dupenv_s(&text, nullptr, name);
    const std::unique_ptr<char, decltype(&std::free)> owned(text, &std::free);
    if (status != 0 || !owned) return {};
    return owned.get();
#else
    const auto* text = std::getenv(name);
    return text ? text : "";
#endif
}

}  // namespace fem::detail
