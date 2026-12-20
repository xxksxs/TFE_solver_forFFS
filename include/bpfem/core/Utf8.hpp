#pragma once

#include <cstddef>
#include <string_view>

namespace fem::text {

// One Unicode scalar encoded in UTF-8, or zero for a malformed prefix.
// E0 and F0 exclude overlong encodings, ED excludes surrogate code points,
// and F4 limits the last code point to U+10FFFF.
inline std::size_t utf8Width(std::string_view s) {
    if (s.empty()) return 0;
    const auto lead = static_cast<unsigned char>(s.front());
    if (lead < 0x80) return 1;
    if (lead < 0xc2 || lead > 0xf4) return 0;
    const std::size_t n = lead < 0xe0 ? 2 : lead < 0xf0 ? 3 : 4;
    if (s.size() < n) return 0;
    for (std::size_t i = 1; i < n; ++i) {
        if ((static_cast<unsigned char>(s[i]) & 0xc0) != 0x80) return 0;
    }
    const auto second = static_cast<unsigned char>(s[1]);
    if ((lead == 0xe0 && second < 0xa0) || (lead == 0xed && second >= 0xa0)
        || (lead == 0xf0 && second < 0x90) || (lead == 0xf4 && second >= 0x90)) return 0;
    return n;
}

inline bool validUtf8(std::string_view s) {
    while (!s.empty()) {
        const auto n = utf8Width(s);
        if (!n) return false;
        s.remove_prefix(n);
    }
    return true;
}

}  // namespace fem::text
