#include "bpfem/app/Application.hpp"

#if defined(_WIN32) && defined(_MSC_VER)
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// Receive the original UTF-16 arguments instead of the process ANSI code
// page. The portable application layer and the JSON output both use UTF-8.
int wmain(int argc, wchar_t** argv) {
    try {
        std::vector<std::string> storage;
        storage.reserve(argc);
        for (int i = 0; i < argc; ++i)
            storage.push_back(std::filesystem::path(argv[i]).u8string());
        std::vector<char*> args;
        args.reserve(storage.size() + 1);
        for (auto& value : storage) args.push_back(value.data());
        args.push_back(nullptr);
        return fem::runApplication(argc, args.data());
    } catch (const std::exception& error) {
        std::cerr << "Application error: " << error.what() << '\n';
        return 1;
    }
}
#else
int main(int argc, char** argv) {
    return fem::runApplication(argc, argv);
}
#endif
