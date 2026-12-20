
//
// MUMPS 5.8.0 Users' Guide, sections 5 and 6.1. 
// ICNTL(n) is id.icntl[n-1] in the C interface. 
//
// Apply overrides after dmumps_c(JOB=-1), which initializes all controls.
//
#pragma once
extern "C" {
#include <dmumps_c.h>
}


struct MumpsStaticOptions {
  // MumpsStaticOptions() = delete;

  // ICNTL(5) 
  // selects the matrix arrays the SOE must supply. Element input
  // requires centralized element matrices and connectivity and precludes BLR.
  enum class ICNTL5 : int {
    Assembled = 0, 
    Elemental = 1,
  }
  matrix_layout = ICNTL5::Assembled;

  // ICNTL(20) 
  // selects the RHS buffers. Modes 1-3 take sparse input and
  // control whether MUMPS exploits its sparsity. Modes 10 and 11 take the same
  // distributed input at solve time. During JOB=9 they request different layouts.
  enum class ICNTL20 : int {
    Dense                 = 0,
    SparseAutomatic       = 1,
    SparseIgnoreSparsity  = 2,
    SparseExploitSparsity = 3,
    DistributedMinCommunication = 10,
    DistributedMatchSolution = 11,
  }
  vector_layout = ICNTL20::Dense;

  // ICNTL(18)
  // selects the assembled matrix layout. 
  // The SOE must supply the matching arrays. 
  // Xara: Both sequential wrappers use 0, OpenSeesMP uses 3.
  enum class ICNTL18 : int {
    Centralized   = 0,
    MappedEntries = 1,       // Host pattern, MUMPS assigns entries to ranks (deprecated).
    DistributedEntries = 2,  // Host pattern, caller distributes numerical entries.
    Distributed = 3,         // Caller distributes both pattern and entries.
  }
  matrixDistribution;

  // ICNTL(21) 
  // gathers the solution on the host (0) or 
  // returns it in caller-allocated per-rank buffers with MUMPS-selected equation indices (1).
  bool distributedSolution = false;

  // ICNTL(19) 
  // forms a Schur complement on caller-selected retained DOFs for
  // static condensation. 
  // Modes 2 and 3 use block-cyclic columns. A one-rank
  // grid centralizes the result. Unsymmetric input returns the full matrix.
  enum class ICNTL19 : int {
    None = 0,
    HostByRows = 1,
    DistributedLowerIfSymmetric = 2,
    DistributedFull = 3,
  }
  schurComplement = ICNTL19::None;

  // ICNTL(26) 
  // uses a Schur complement from ICNTL(19). 
  // Mode 0 solves the interior with retained DOFs set to zero. 
  // Mode 1 condenses the load onto those DOFs. 
  // Mode 2 recovers interior values given the retained solution.
  enum class ICNTL26 : int {
    Interior = 0, 
    CondenseLoad = 1, 
    ExpandSolution = 2,
  }
  schurSolve = ICNTL26::Interior;

  // ICNTL(28)
  // selects how analysis runs. 
  // Sequential ordering via ICNTL(7) still permits MPI factorization and solve. 
  // Parallel analysis needs a parallel ordering package and a sufficiently large matrix.
  enum class ICNTL28 : int {
    Automatic = 0, 
    Sequential = 1, 
    Parallel = 2,
  }
  analysis = ICNTL28::Sequential;

  // ICNTL(27) 
  // groups load cases or sensitivities that share factors. 
  //   k=0 solves one RHS at a time. 
  //   k>0 groups up to k columns. 
  //   k<0 groups up to k with in-core factors or 2*k with out-of-core factors.
  int rhsBlockSize = -32;

  // ICNTL(30)
  // computes selected inverse entries (1) using a caller-supplied
  // sparse index pattern. For K^-1, entry (i,j) is displacement i under a unit
  // load at DOF j. The ordinary solve uses 0.
  bool selectedInverse = false;

  // ICNTL(15) 
  // groups equations for ordering and symbolic factorization.
  //   k = 0 uses individual equations. 
  //   k < 0 assumes fixed blocks of k (k divides N).
  //         Check that active equation numbers still group the nodal DOFs after
  //         constraints. 
  //   k = 1 uses an explicit block description for variable-size
  //         blocks. MUMPS disables scaling when block analysis is active.
  int equationBlockSize = 0;


  // ICNTL(25) 
  // requests an ordinary solution (0), one null-space vector
  // (1 through INFOG(28)), or the full basis (-1, one output column per vector).
  // To request vectors, first detect deficiency with ICNTL(24) or ICNTL(56).
  // For a compatible singular system, 0 returns one possible solution.
  int nullSpaceVector = 0;

  // ICNTL(31) 
  // controls factor retention. 
  // Mode 1 suits a Schur complement, determinant or inertia query with no later solve. 
  // Mode 2 keeps only U for an unsymmetric system, e.g. to recover null-space vectors.
  enum class ICNTL31 : int {
    KeepFactors = 0, 
    DiscardAll = 1, 
    KeepUpper = 2,
  }
  static constexpr
  retain_factors = ICNTL31::KeepFactors;



  // ICNTL(32)
  // performs ordinary reusable factorization (0), or forward
  // elimination of known dense loads during factorization (1). Mode 1 leaves
  // only back substitution for those loads, can discard L for unsymmetric
  // problems, and disables iterative refinement and error analysis.
  bool forwardEliminationDuringFactorization = false;

  // ICNTL(33) 
  // computes the determinant when nonzero. 
  // For a real tangent,
  //   det(K) = RINFOG(12) * 2^INFOG(34). 
  // The mantissa gives the sign needed for continuation. 
  // This requires a MUMPS getDeterminant() implementation.
  // MUMPS excludes null and statically replaced pivots from this product.
  bool computeDeterminant = false;
};


struct MumpsUnusedOptions {

  // ICNTL(1), ICNTL(2), ICNTL(3) 
  // select Fortran units for errors, rank-local
  // diagnostics and global statistics respectively. 
  // A nonpositive unit silences that stream. 
  // Unit 6 normally writes to stdout.
  int stream_error  = -1;
  int stream_local  = -1;
  int stream_global = -1;

  // ICNTL(11) 
  // measures linear solve accuracy. 
  // Mode 2 returns norms, a scaled
  // residual and backward errors in RINFOG(4-8). 
  // Mode 1 also estimates forward
  // error and condition numbers in RINFOG(9-11) at substantially greater cost.
  // Refinement and error analysis require one RHS and centralized RHS/solution.
  enum class ICNTL11 : int {
    None = 0, 
    Full = 1, 
    MainStatistics = 2,
  }
  constexpr static
  errorAnalysis = ICNTL11::None;
};


struct MumpsUserOptions {

  // ICNTL(7) 
  // selects the fill-reducing elimination order during sequential
  // analysis. INFOG(7) reports the method used.
  // An unavailable ordering package falls back to automatic selection.
  enum class ICNTL7 : int {
    AMD = 0,          // Approximate minimum degree.
    User = 1,         // Caller supplies PERM_IN. Requires wrapper support.
    AMF = 2,          // Approximate minimum fill.
    Scotch = 3,       // Requires SCOTCH.
    PORD = 4,         // Included in the bundled build.
    METIS = 5,        // Requires METIS.
    QAMD = 6,         // AMD with quasi-dense row detection, e.g. for constraints.
    Automatic = 7,    // Choose using matrix, processor count and available methods.
  }
  numbering = ICNTL7::Automatic;

  // ICNTL(29) 
  // chooses the orderer for parallel analysis. 
  // The bundled MUMPS targets link PORD only. 
  // Modes 1 and 2 require the corresponding library.
  enum class ICNTL29 : int {
    Automatic = 0, 
    PTScotch = 1, 
    ParMETIS = 2,
  }
  parallelOrdering = ICNTL29::Automatic;

  // ICNTL(12) 
  // orders centralized, assembled general symmetric matrices
  // (matrixType 2).
  enum class ICNTL12 : int {
    Automatic       = 0, 
    Ordinary        = 1, 
    CompressedGraph = 2, // groups candidate pivots from matching
    ConstrainedAMF  = 3, // constrains AMF ordering and requires ICNTL(7)=2
  }
  symmetricOrdering = ICNTL12::Automatic;

  // ICNTL(8) 
  // scales equations before factorization. 
  // INFOG(33) reports the scaling actually applied.
  enum class ICNTL8 : int {
    None = 0,
    Diagonal = 1,
    Column = 3,
    Infinity = 4,     // Row and column infinity norms.
    Iterative = 7,    // Iterative row and column scaling.
    Iterative02 = 8,  // More thorough and costlier than 7.
    Automatic = 77,   // Off for real symmetric positive-definite matrices.
    // UNUSED
    // -1 for caller-provided scaling vectors and 
    // -2 for scaling computed by matching during analysis. 
    // NOTES
    // Symmetric matrices exclude 3 and 4. 
    // Distributed assembled input supports scaling by 7, 8 or 77.
  }
  scaling = ICNTL8::Automatic;

  // ICNTL(10)
  // refines a linear solution by solving for residual corrections with the same factors. 
  // 0 disables refinement (the MUMPS default). Positive
  // k allows up to k corrections, stopping at backward-error tolerance CNTL(2)
  // or on insufficient progress. Negative -k performs exactly k corrections.
  int iterations = 1;

  // ICNTL(14)
  // adds a percentage margin to the factorization workspace estimate.
  // 0 uses the base estimate, 50 adds 50%, and 100 doubles it.
  // Numerical pivoting can create extra fill, especially for indefinite tangents.
  // Increase this margin on INFOG(1) = -8 (integer work array too small) or
  // -9 (numerical work array too small). 
  // ICNTL(23) sets the per-rank MB budget.
  // OpenSees requests 20. Native MUMPS defaults range from 20 to 35 with rank
  // count, or 5 for a one-process symmetric positive-definite factorization.
  int workspace_increase = 20;


  // ICNTL(4)
  // controls output to the enabled streams. 
  //   k <= 0 are silent,
  //   k  = 1 prints errors, 
  //   k  = 2 adds warnings and main statistics, 
  //   k  = 3 prints abbreviated diagnostics, 
  //   k >= 4 prints detailed input and output parameters.
  int verbosity = 0;


  // ICNTL(6) 
  // matches rows and columns to improve the diagonal before ordering.
  // For general symmetric matrices it helps select 1x1 and 2x2 pivots.
  // Modes 2-6 need numerical values during analysis. 
  // Mode 5 suits augmented systems with a zero multiplier block. 
  // SPD and distributed inputs skip matching.
  enum class ICNTL6 : int {
    None = 0,
    Structural = 1,        // Maximize the number of matched diagonal entries.
//  MaxMin = 2,            // Maximize the smallest matched magnitude.
//  MaxMinVariant = 3,
//  MaxSum = 4,            // Maximize the sum of matched magnitudes.
//  MaxProduct = 5,        // Maximize their product. Can supply scaling for ICNTL(8).
//  MaxProductVariant = 6, // Costlier matching algorithm.
    Automatic = 7,
  }
  matching = ICNTL6::Automatic;


  // ICNTL(13) 
  // controls the final dense front. 
  //   k =-1 always splits the root.
  //   k = 0 allows ScaLAPACK for a large root when available. 
  //   k > 0 uses a sequential root and allows splitting when the worker count exceeds k.
  // The bundled build disables ScaLAPACK and defaults to 1. 
  // For real symmetric tangents INFOG(12) counts negative pivots, 
  // excluding a ScaLAPACK root.
  int rootParallelism = 1;


  // ICNTL(16) 
  // controls OpenMP threads in an OpenMP-enabled MUMPS build.
  //   k = 0 inherits the application setting. 
  //   k > 0 uses k threads during a MUMPS call, then restores the previous setting.
  int threads = 0;

  // ICNTL(22) 
  // keeps factors in RAM (0) or writes full-rank factors to disk (1). 
  // Each solve then reads from scratch storage. 
  // BLR factors stay in RAM when stored in low-rank form. 
  // OOC_TMPDIR and OOC_PREFIX select the files.
  bool outOfCore = false;

  // ICNTL(23) 
  // budgets internal MUMPS workspace in decimal MB per working MPI rank. 
  // 0 sizes it from the analysis estimate and ICNTL(14). 
  // A positive value sets the budget. 
  // Model and other application storage are additional.
  int workspaceLimitMB = 0;

  // ICNTL(24) 
  // detects null pivot rows. With 0 a null pivot can give error -10.
  // With 1 factorization can continue using the threshold set by CNTL(3).
  // INFOG(28) gives the deficiency and PIVNUL_LIST identifies equations for
  // mapping back to nodes and DOFs when diagnosing an unrestrained mechanism.
  bool detectNullPivots = false;


  // ICNTL(35) 
  // enables block low-rank (BLR) compression before analysis.
  // Mode 1 currently selects 2. Mode 2 also saves memory during solves.
  // Mode 3 keeps full-rank factors for solves. CNTL(7) is the absolute
  // dropping tolerance (default 0). A larger tolerance trades accuracy for
  // compression, so matrix scaling matters.
  enum class ICNTL35 : int {
    None = 0, 
    Automatic = 1, 
    FactorAndSolve = 2, 
    FactorOnly = 3,
  }
  lowRank = ICNTL35::None;

  // ICNTL(36) 
  // selects standard BLR updates (0, UFSC) or earlier compression
  // (1, UCFS), which can reduce arithmetic and affect accuracy.
  enum class ICNTL36 : int {
    UFSC = 0, 
    UCFS = 1,
  }
  lowRankVariant = ICNTL36::UFSC;

  // ICNTL(37) 
  // keeps intermediate contribution blocks full-rank (0) or
  // compresses them (1) to save peak memory at the cost of extra operations.
  bool compressContributionBlocks = false;

  // ICNTL(38) and ICNTL(39) 
  // forecast storage for BLR factors and contribution blocks respectively. 
  // Each is in thousandths of full size (0-1000). 
  // Thus 600 forecasts 60% retained storage. 
  // CNTL(7) controls actual compression.
  int estimatedFactorStorage = 600;
  int estimatedContributionStorage = 500;

  // ICNTL(48)
  // enables concurrent work on independent elimination-tree branches.
  // 0 disables it. 
  // 1 needs an OpenMP-enabled build and multiple threads per rank.
  bool treeParallelism = false;

  // ICNTL(49) 
  // shrinks the main work array after factorization when the factors
  // are kept for later solves. 
  // Mode 1 respects ICNTL(23) during reallocation.
  // Mode 2 permits temporary use of memory above that limit.
  enum class ICNTL49 : int {
    None         = 0,
    WithinBudget = 1,
    AllowTemporaryExcess = 2,
  }
  compactWorkspace = ICNTL49::None;

  // ICNTL(56) 
  // selects standard factorization (0) or experimental rank detection (1). 
  // Set 1 before analysis to postpone suspect pivots and use
  // an SVD on the final dense front. 
  // INFOG(28) reports deficiency. Returned
  // singular values describe that front. ICNTL(25) can recover mechanism shapes.
  bool rankRevealing = false;

  // ICNTL(58)
  // selects a separate symbolic factorization when needed after a
  // caller-supplied or centralized METIS ordering.
  enum class ICNTL58 : int {
    QuotientGraph = 1, 
    ColumnCounts  = 2,
  }
  symbolicFactorization = ICNTL58::ColumnCounts;


  int apply(const MumpsStaticOptions&, DMUMPS_STRUC_C& id) const
  {
    id.icntl[ 0] = -1;
    id.icntl[ 1] = -1;
    id.icntl[ 2] = -1;
    id.icntl[ 3] = verbosity;
    id.icntl[ 6] = static_cast<int>(numbering);
    id.icntl[ 7] = static_cast<int>(scaling);
    id.icntl[ 9] = iterations;
    id.icntl[13] = static_cast<int>(workspace_increase);
    id.icntl[15] = threads;
    return 0;
  }
};
