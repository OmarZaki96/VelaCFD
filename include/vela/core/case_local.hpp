// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Settings that a case sets while it is read and that the code reads later,
// such as its dialect (v2412, OpenFOAM 13) or the OpenFOAM 13 geometry rules.
//
// A process has one value of each. `vela ensemble` runs several cases at once
// in one process, so it gives each case its own set (a CaseFrame, made active
// on the case's thread with CaseFrameScope). The host-parallel loops (OpenMP
// regions, hostParallelFor) that a case starts see that case's frame too.
//
// A CaseLocal must be an object at namespace scope, so that every one exists
// (and has its slot) before main, and so before any frame is made.

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

namespace vela {

class CaseFrame;

namespace detail {
// The calling thread's frame (nullptr: the process's values).
inline thread_local CaseFrame* caseFrame = nullptr;

using CaseLocalMaker = std::shared_ptr<void> (*)(const void* init);
// Registers a CaseLocal: its slot in every frame made from now on.
std::size_t registerCaseLocal(CaseLocalMaker make, const void* init);
}  // namespace detail

inline CaseFrame* currentCaseFrame() { return detail::caseFrame; }

// One case's values of every CaseLocal, each starting at its initial value.
class CaseFrame {
public:
    CaseFrame();
    CaseFrame(const CaseFrame&) = delete;
    CaseFrame& operator=(const CaseFrame&) = delete;
    void* slot(std::size_t i) const {
        if (i >= slots_.size())
            throw std::logic_error("CaseLocal made after a CaseFrame (a CaseLocal must be at namespace scope)");
        return slots_[i].get();
    }

private:
    std::vector<std::shared_ptr<void>> slots_;
};

// Makes `frame` the calling thread's frame until the scope ends.
class CaseFrameScope {
public:
    explicit CaseFrameScope(CaseFrame* frame) : previous_(detail::caseFrame) { detail::caseFrame = frame; }
    ~CaseFrameScope() { detail::caseFrame = previous_; }
    CaseFrameScope(const CaseFrameScope&) = delete;
    CaseFrameScope& operator=(const CaseFrameScope&) = delete;

private:
    CaseFrame* previous_;
};

// Gives the threads of an OpenMP region the frame of the thread that starts
// it: declare one just before the region and name it in the region's
// firstprivate clause (each thread's copy sets the frame; its end restores).
class OmpCaseFrame {
public:
    OmpCaseFrame() : frame_(detail::caseFrame) {}
    OmpCaseFrame(const OmpCaseFrame& o) : frame_(o.frame_), previous_(detail::caseFrame), copy_(true) {
        detail::caseFrame = frame_;
    }
    OmpCaseFrame& operator=(const OmpCaseFrame&) = delete;
    ~OmpCaseFrame() {
        if (copy_) detail::caseFrame = previous_;
    }

private:
    CaseFrame* frame_;
    CaseFrame* previous_ = nullptr;
    bool copy_ = false;
};

template <class T>
class CaseLocal {
public:
    explicit CaseLocal(T init = T{}) : init_(init), process_(init), index_(detail::registerCaseLocal(&make, &init_)) {}
    T& get() {
        CaseFrame* f = detail::caseFrame;
        return f ? *static_cast<T*>(f->slot(index_)) : process_;
    }

private:
    static std::shared_ptr<void> make(const void* init) { return std::make_shared<T>(*static_cast<const T*>(init)); }
    const T init_;
    T process_;
    std::size_t index_;
};

}  // namespace vela
