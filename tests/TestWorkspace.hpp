#pragma once

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>

namespace bpfem_test {

// Tests from multiple independent build trees can run concurrently. Only
// remove a directory successfully created by this process.
inline const std::filesystem::path& fixtureRoot() {
    struct Workspace {
        std::filesystem::path path;
        Workspace() {
            const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
            for (int i = 0; i < 100; ++i) {
                path = std::filesystem::temp_directory_path() /
                    ("bpfem-test-" + std::to_string(stamp) + "-" + std::to_string(i));
                if (std::filesystem::create_directory(path)) return;
            }
            throw std::runtime_error("Could not reserve a private I/O test directory");
        }
        ~Workspace() {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    };
    static const Workspace workspace;
    return workspace.path;
}

}  // namespace bpfem_test
