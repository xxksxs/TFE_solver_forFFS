#include "bpfem/core/RunEnvironment.hpp"
#include "ReportFormatting.hpp"

#include "bpfem/core/Logger.hpp"

#include <array>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <sstream>
#include <thread>

#if defined(_WIN32)
  #define WIN32_LEAN_AND_MEAN
  #define NOMINMAX
  #include <windows.h>
  #include <intrin.h>
#elif defined(__linux__)
  #include <sys/utsname.h>
  #include <unistd.h>
  #include <fstream>
#endif

#ifdef BPFEM_USE_MKL
  #include <mkl_service.h>
#endif

namespace fem {

namespace {

// CPU brand string via CPUID leaves 0x80000002 - 0x80000004 on x86; falls
// back to "n/a" elsewhere.
std::string queryCpuBrand() {
#if defined(_WIN32) || defined(__GNUC__)
  #if defined(_MSC_VER)
    int cpuInfo[4] = {-1};
    __cpuid(cpuInfo, static_cast<int>(0x80000000U));
    const unsigned maxExt = static_cast<unsigned>(cpuInfo[0]);
    if (maxExt < 0x80000004U) {
        return "n/a";
    }
    char brand[0x40] = {};
    for (unsigned i = 0; i < 3; ++i) {
        __cpuid(cpuInfo, static_cast<int>(0x80000002U + i));
        std::memcpy(brand + i * std::size_t{16}, cpuInfo, sizeof(cpuInfo));
    }
    // The brand string is space-padded; trim leading whitespace.
    std::string s(brand);
    const auto first = s.find_first_not_of(" \t");
    return (first == std::string::npos) ? std::string("n/a") : s.substr(first);
  #else
    return "n/a";  // GCC/Clang on x86 could use __get_cpuid; out of MVP scope
  #endif
#else
    return "n/a";
#endif
}

std::string queryHostName() {
#if defined(_WIN32)
    wchar_t buf[MAX_COMPUTERNAME_LENGTH + 1] = {};
    DWORD sz = MAX_COMPUTERNAME_LENGTH + 1;
    if (GetComputerNameW(buf, &sz)) {
        return std::filesystem::path(buf).u8string();
    }
#elif defined(__linux__)
    char buf[256] = {};
    if (gethostname(buf, sizeof(buf) - 1) == 0) {
        return std::string(buf);
    }
#endif
    return "n/a";
}

std::string queryOsDescription() {
#if defined(_WIN32)
    // GetVersionEx is affected by the application manifest and can report
    // Windows 8 on a newer system. Do not label it as the installed OS.
    return "Windows";
#elif defined(__linux__)
    utsname u{};
    if (uname(&u) == 0) {
        auto out = report::checkedStream();
        out << u.sysname << " " << u.release;
        return out.str();
    }
    return "Linux (unknown)";
#elif defined(__APPLE__)
    return "macOS";
#else
    return "n/a";
#endif
}

std::string queryMemoryDescription() {
#if defined(_WIN32)
    MEMORYSTATUSEX info{};
    info.dwLength = sizeof(info);
    if (GlobalMemoryStatusEx(&info)) {
        auto out = report::checkedStream();
        const double totalGb = static_cast<double>(info.ullTotalPhys) / (1024.0 * 1024.0 * 1024.0);
        const double availGb = static_cast<double>(info.ullAvailPhys) / (1024.0 * 1024.0 * 1024.0);
        out.setf(std::ios::fixed);
        out.precision(2);
        out << totalGb << " GiB total, " << availGb << " GiB available";
        return out.str();
    }
#elif defined(__linux__)
    std::ifstream meminfo("/proc/meminfo");
    long long memTotalKb = 0, memAvailKb = 0;
    std::string line;
    while (std::getline(meminfo, line)) {
        if (line.rfind("MemTotal:", 0) == 0) {
            std::sscanf(line.c_str(), "MemTotal: %lld kB", &memTotalKb);
        } else if (line.rfind("MemAvailable:", 0) == 0) {
            std::sscanf(line.c_str(), "MemAvailable: %lld kB", &memAvailKb);
        }
    }
    if (memTotalKb > 0) {
        auto out = report::checkedStream();
        out.setf(std::ios::fixed);
        out.precision(2);
        out << (memTotalKb / (1024.0 * 1024.0)) << " GiB total, "
            << (memAvailKb / (1024.0 * 1024.0)) << " GiB available";
        return out.str();
    }
#endif
    return "n/a";
}

std::string queryRuntimeDescription() {
    auto out = report::checkedStream();
#ifdef BPFEM_USE_MKL
    char mklVersion[256] = {};
    mkl_get_version_string(mklVersion, sizeof(mklVersion));
    // The MKL string contains trailing spaces; trim.
    std::string mkl(mklVersion);
    while (!mkl.empty() && mkl.back() == ' ') mkl.pop_back();
    out << "MKL: " << mkl;
    out << ", MKL threads=" << mkl_get_max_threads();
#else
    out << "MKL: disabled";
#endif
    out << ", std::thread::hardware_concurrency=" << std::thread::hardware_concurrency();
    return out.str();
}

std::string queryBuildString() {
    auto out = report::checkedStream();
#if defined(_MSC_VER)
    out << "MSVC " << (_MSC_VER / 100) << "." << (_MSC_VER % 100);
#elif defined(__clang__)
    out << "Clang " << __clang_major__ << "." << __clang_minor__ << "." << __clang_patchlevel__;
#elif defined(__GNUC__)
    out << "GCC " << __GNUC__ << "." << __GNUC_MINOR__ << "." << __GNUC_PATCHLEVEL__;
#else
    out << "unknown compiler";
#endif

#if defined(NDEBUG)
    out << " / Release";
#else
    out << " / Debug";
#endif

#ifdef BPFEM_USE_MKL
    out << " / BPFEM_USE_MKL=ON";
#else
    out << " / BPFEM_USE_MKL=OFF";
#endif

#ifdef BPFEM_USE_MUMPS
    out << " / BPFEM_USE_MUMPS=ON";
#ifdef BPFEM_MUMPS_HEADER_VERSION
    out << " (headers " << BPFEM_MUMPS_HEADER_VERSION << ")";
#endif
#else
    out << " / BPFEM_USE_MUMPS=OFF";
#endif

#ifdef BPFEM_OUTPUT_PARAVIEW
    out << " / BPFEM_OUTPUT_PARAVIEW=ON";
#else
    out << " / BPFEM_OUTPUT_PARAVIEW=OFF";
#endif

    return out.str();
}

std::string joinCommandLine(int argc, char** argv) {
    auto out = report::checkedStream();
    for (int i = 0; i < argc; ++i) {
        if (i > 0) out << ' ';
        const std::string a = argv[i];
        // Quote any argv that contains a space so the log line is
        // copy-paste reproducible.
        if (a.find(' ') != std::string::npos) {
            out << '"' << a << '"';
        } else {
            out << a;
        }
    }
    return out.str();
}

}  // namespace

RunEnvironment captureRunEnvironment(int argc, char** argv) {
    RunEnvironment env;
    for (int i = 0; i < argc; ++i) env.arguments.emplace_back(argv[i]);
    env.solverVersion = "bp_fem_solver 2026R1";
    env.buildString = queryBuildString();
    env.runtimeString = queryRuntimeDescription();
    env.hostName = queryHostName();
    env.osDescription = queryOsDescription();
    {
        const std::string brand = queryCpuBrand();
        auto cpuOut = report::checkedStream();
        cpuOut << brand << ", " << std::thread::hardware_concurrency() << " logical cores";
        env.cpuDescription = cpuOut.str();
    }
    env.memoryDescription = queryMemoryDescription();
    env.commandLine = joinCommandLine(argc, argv);
    try {
        env.workingDirectory = std::filesystem::current_path().u8string();
    } catch (const std::filesystem::filesystem_error&) {
        env.workingDirectory = "n/a";
    }
    return env;
}

void writeEnvHeader(Logger& log, const RunEnvironment& env) {
    log.env("solver", env.solverVersion);
    log.env("build", env.buildString);
    log.env("runtime", env.runtimeString);
    log.env("host", env.hostName + ", " + env.osDescription);
    log.env("cpu", env.cpuDescription);
    log.env("memory", env.memoryDescription);
    log.env("cmdline", env.commandLine);
    log.env("cwd", env.workingDirectory);
}

}  // namespace fem
