// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM's file handlers for decomposed cases (-fileHandler, -ioRanks,
// -roots; FOAM_FILEHANDLER and FOAM_IORANKS in the environment):
//
//   uncollated        one directory per processor, processor<N>/ (default);
//   masterUncollated  the same layout (OpenFOAM's master process does the
//                     reading and writing; for VelaCFD the same files);
//   collated          one file per object for all processors:
//                     processors<n>/<time>/<object> holds a
//                     decomposedBlockData list of every processor's file, and
//                     with -ioRanks '(0 r1 r2 ...)' one directory per group of
//                     ranks, processors<n>_<first>-<last>/, written by the
//                     group's first rank in its own root.
//
// -roots '("<dir1>" "<dir2>" ...)' gives the case root of ranks 1, 2, ...
// (the case name is the master's): rank r's processor directory is then
// <root>/<case name>/processor<r>.
//
// Reading follows OpenFOAM's union of processor<N>, processors<n> and
// processors<n>_<a>-<b>: whichever holds a file provides it. VelaCFD's
// solvers and tools read and write processor directories; with collated
// files they work in a staging copy (<case>/.velaCollated/processor<N>)
// filled from the collated files before the run (explode) and gathered into
// them after it (collate). Objects under <time>/uniform are written once
// per directory, as plain files (processor 0's), as OpenFOAM does.

#include <functional>
#include <string>
#include <vector>

namespace vela::io::fileHandler {

enum class Kind { uncollated, masterUncollated, collated };

struct Settings {
    Kind kind = Kind::uncollated;
    std::vector<int> ioRanks;         // -ioRanks: first ranks of the I/O groups (0 is added)
    std::vector<std::string> roots;   // -roots: case roots of ranks 1, 2, ...
};
Settings& settings();
const char* kindName(Kind k);

// Removes -fileHandler <name>, -ioRanks <list> and -roots <list> (single or
// double dash) from the arguments, after reading FOAM_FILEHANDLER and
// FOAM_IORANKS from the environment. Throws on an unknown handler.
void takeOptions(std::vector<std::string>& args);
// The same for main's argc/argv (the arguments are moved down).
void takeOptions(int& argc, char** argv);

// The directory of processor `proc`'s files: the staging copy while one is
// active, else <root of proc>/<case name>/processor<proc>.
std::string processorDir(const std::string& caseDir, int proc);

// The number of processors of the decomposition: the processor<N>
// directories, or the <n> of processors<n>[_a-b] (0 if none).
int nProcessors(const std::string& caseDir);
// True when the case has processors<n>[_a-b] directories.
bool hasCollated(const std::string& caseDir);

// Writes processor `proc`'s view of the case's collated directories into
// `target` (the files it lacks; existing files are kept): plain files as
// they are, decomposedBlockData files as the processor's block.
void explode(const std::string& caseDir, int nProcs, int proc, const std::string& target);

// One collated file: the blocks of a group of processors (a missing block is
// written empty).
std::string collatedFile(const std::string& location, const std::string& object,
                         const std::vector<const std::string*>& blocks);

// The I/O group directory name of processor `proc` (processors<n> or
// processors<n>_<a>-<b>) and the group's first rank.
std::string groupDir(int nProcs, int proc, int* first = nullptr, int* last = nullptr);

// Serial tools (decomposePar, reconstructPar): gathers the files of
// sourceDir(p) for every processor into the collated directories of
// caseDir (the files under `only`, if given, relative to the processor
// directory: e.g. a time name).
void collateSerial(const std::string& caseDir, int nProcs, const std::function<std::string(int)>& sourceDir,
                   const std::vector<std::string>& only = {});

// Staging for serial tools: processorDir() returns <case>/.velaCollated/
// processor<N>, filled by explode(); endStage removes it.
void beginStage(const std::string& caseDir, int nProcs);
void endStage();
bool staging();

// Decomposed solver runs (after MPI is started): with the collated handler,
// explodes this rank's files into its staging directory; with any handler,
// fills a missing processor<N> from collated directories. endRun gathers the
// files the run wrote into the collated directories and removes the staging.
void beginRun(const std::string& caseDir);
void endRun();

}  // namespace vela::io::fileHandler
