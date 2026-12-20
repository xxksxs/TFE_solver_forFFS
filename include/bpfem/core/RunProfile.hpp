#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace fem {

// Inclusive elapsed wall time, summed over calls (including exceptional exits).
// No timer or allocation in the element, matrix-entry or vector-entry loops.
struct RunProfile {
    struct Stage {
        std::uint64_t calls = 0;
        double seconds = 0.;
    };
    // Structural sizes of the actual systems at the full-order solver
    // boundary. Upper triangular CSR counts include explicit zero slots.
    struct Systems {
        std::size_t count = 0;
        std::size_t minRows = 0, maxRows = 0;
        std::size_t minEntries = 0, maxEntries = 0;
        void observe(std::size_t rows, std::size_t entries) noexcept {
            minRows = count ? std::min(minRows, rows) : rows;
            maxRows = std::max(maxRows, rows);
            minEntries = count ? std::min(minEntries, entries) : entries;
            maxEntries = std::max(maxEntries, entries);
            ++count;
        }
    };
    Stage projectImport, meshImport, edgeTopology, portEigensolve;
    Stage elementIntegration, affineAssembly, frequencyAssembly;
    Stage modalElementAssembly, modalMatrix;
    Stage linearResidual, sparseMultiply;
    Stage wcaweTaylor, wcaweCorrectedRhs, wcaweTriangularAction;
    Stage wcaweRecurrenceResidual, wcaweSampleResidual;
    std::uint64_t wcaweMgsCandidateCopyBytes = 0;
    Systems systems;
};

// Only the calling thread records stages. Parallel kernels are timed around
// dispatch + join. Nested applications restore the caller even on failure.
class ProfileScope {
public:
    explicit ProfileScope(RunProfile& profile) noexcept
        : previous_(std::exchange(current_, &profile)) {}
    ~ProfileScope() { current_ = previous_; }
    ProfileScope(const ProfileScope&) = delete;
    ProfileScope& operator=(const ProfileScope&) = delete;
    static RunProfile* current() noexcept { return current_; }

private:
    inline static thread_local RunProfile* current_ = nullptr;
    RunProfile* previous_;
};

class StageTimer {
    using Clock = std::chrono::steady_clock;
public:
    explicit StageTimer(RunProfile::Stage RunProfile::*member) noexcept {
        if (auto* profile = ProfileScope::current()) {
            stage_ = &(profile->*member);
            start_ = Clock::now();
        }
    }
    ~StageTimer() {
        if (stage_) {
            stage_->seconds += std::chrono::duration<double>(Clock::now() - start_).count();
            ++stage_->calls;
        }
    }
    StageTimer(const StageTimer&) = delete;
    StageTimer& operator=(const StageTimer&) = delete;

private:
    RunProfile::Stage* stage_ = nullptr;
    Clock::time_point start_;
};

}  // namespace fem
