//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Description: This file contains the class definition for SparseGenCSC.
// It stores a general sparse matrix in Compressed Sparse Column (CSC) format
// with a hashed scatter cache for fast element assembly.
//
// Ported from OpenSees/xara into OpenSees-Master.
//
#ifndef SparseGenCSC_h
#define SparseGenCSC_h

#include <LinearSOE.h>
#include <Vector.h>

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

class UmfpackSolver02;
class Channel;
class FEM_ObjectBroker;
class Graph;
class ID;
class Matrix;

class SparseGenCSC : public LinearSOE
{
public:
    static constexpr std::size_t DefaultScatterCacheSize = 256u * 1024u * 1024u;

    explicit SparseGenCSC(UmfpackSolver02 &theSolver,
                          std::size_t maxScatterBytes = DefaultScatterCacheSize);
    SparseGenCSC();
    ~SparseGenCSC() override;

    SparseGenCSC(const SparseGenCSC &) = delete;
    SparseGenCSC &operator=(const SparseGenCSC &) = delete;
    SparseGenCSC(SparseGenCSC &&) = delete;
    SparseGenCSC &operator=(SparseGenCSC &&) = delete;

    int getNumEqn(void) const override;
    int setSize(Graph &theGraph) override;
    int addA(const Matrix &m, const ID &id, double fact = 1.0) override;
    int addB(const Vector &v, const ID &id, double fact = 1.0) override;
    int setB(const Vector &v, double fact = 1.0) override;

    void zeroA(void) override;
    void zeroB(void) override;

    const Vector &getX(void) override;
    const Vector &getB(void) override;
    double normRHS(void) override;

    void setX(int loc, double value) override;
    void setX(const Vector &x) override;

    int getSparseA(ID &rowIndices, ID &colIndices, Vector &values, int baseIndex = 0) override;
    int getSparseA(std::vector<int> &rowIndices, std::vector<int> &colIndices,
                   std::vector<double> &values, int baseIndex = 0) override;

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel,
                 FEM_ObjectBroker &theBroker) override;

    const std::vector<int> &getPointers() const { return Ap; }
    const std::vector<int> &getRowIndices() const { return Ai; }
    const std::vector<double> &getValues() const { return Ax; }

    int *rawPointers() { return Ap.data(); }
    int *rawRowIndices() { return Ai.data(); }
    double *rawValues() { return Ax.data(); }

    friend class UmfpackSolver02;

private:
    struct CellCache {
    public:
        explicit CellCache(std::size_t maxScatterBytes)
          : scatterCache(),
            scatterCacheBytes(0),
            maxScatterCacheBytes(maxScatterBytes)
        {
            scatterCache.max_load_factor(0.5F);
        }

        struct Scatter {
            int size = 0;
            std::vector<int> data;

            bool matches(const ID &id) const;
            std::size_t storageSize() const;
        };

        static constexpr int MinimumScatterSize = 3;
        static constexpr std::size_t ScatterCacheEntryOverhead = 8u * sizeof(void *);

        void reset() {
            scatterCache.clear();
            scatterCache.rehash(0);
            scatterCacheBytes = 0;
        }
        bool canCache(std::size_t bytes) const;
        std::uint64_t hash(const ID &id) const;
        void buildScatter(const ID &id, Scatter &scatter, int size,
                          const std::vector<int> &Ap, const std::vector<int> &Ai);

        std::unordered_multimap<std::uint64_t, Scatter> scatterCache;
        std::size_t scatterCacheBytes;
        std::size_t maxScatterCacheBytes;
    } cache;

    void assembleCached(const Matrix &m, const CellCache::Scatter &scatter, double fact);
    void assembleUncached(const Matrix &m, const ID &id, double fact);

    Vector X;
    Vector B;
    std::vector<double> Ax;
    std::vector<int> Ap;
    std::vector<int> Ai;
};

#endif
