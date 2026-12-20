#pragma once

#include <stdexcept>

namespace fastsweep_tests {

// Catch only the requested failure category. In particular, allocation errors
// and backend failures must not make a malformed-input test pass.
template<class Error, class Operation>
bool rejects(Operation operation) {
    try {
        operation();
    } catch (const Error&) {
        return true;
    }
    return false;
}

}  // namespace fastsweep_tests
