#pragma once

#include "bpfem/core/Utf8.hpp"
#include <cstdio>
#include <string>
#include <string_view>

namespace fem::report {

// Preserve UTF-8 and escape every ASCII control byte (RFC 8259 section 7).
inline std::string jsonEscape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 2);
    std::string_view pending(s);
    while (!pending.empty()) {
        const char c = pending.front();
        if (static_cast<unsigned char>(c) >= 0x80) {
            // Input identities are checked during import. A platform diagnostic
            // may still contain a broken byte. Keep even fatal reports readable.
            const auto width = text::utf8Width(pending);
            if (width) out.append(pending.substr(0, width));
            else out += "\\ufffd";
            pending.remove_prefix(width ? width : 1);
            continue;
        }
        pending.remove_prefix(1);
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20U) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned>(c));
                    out += buf;
                } else {
                    out += c;
                }
        }
    }
    return out;
}

}  // namespace fem::report
