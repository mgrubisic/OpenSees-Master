"""
safe_ops.py
===========
Lightweight, zero-overhead Python safety wrapper (:class:`SafeModel`) around
``openseespy.opensees``, inspired by Xara's safer modeling conventions while
remaining 100% compatible with standard OpenSeesPy and parallel OpenSeesPy-MP.

Catches silent, hard-to-debug OpenSeesPy failure modes early:

1. **Explicit load-pattern verification** (Xara style):
   ``m.load(node, *vals, pattern=1)``, ``m.eleLoad(..., pattern=1)``,
   ``m.sp(node, dof, *vals, pattern=1)`` verify that ``pattern`` exists and is
   the currently active ``Plain`` pattern (preventing silently misattached loads).
2. **Chained MP-constraint detection (OpenSees Issue #1443):**
   Tracks ``equalDOF`` / ``rigidLink`` / ``rigidDiaphragm`` edges and flags any
   chain ``A -> B -> C`` when ``Transformation`` constraints are active (or
   when ``eigen()`` would silently fall back to ``Transformation``).
3. **Eigenvalue solver / ``Auto`` constraint guard:**
   Blocks or warns on ``eigen("-fullGenLapack", ...)`` / ``"-symmBandLapack"``
   whenever ``Auto`` or ``Penalty`` constraints are active (preventing spurious
   penalty modes at ``lambda = 1.0``, ``T = 6.2832 s`` from ``PenaltyMP_FE``).
4. **Parallel OpenSeesPy-MP (``_PARALLEL_INTERPRETERS``) guards:**
   * Prevents calling ``partition()`` more than once.
   * Flags (or auto-upgrades when ``auto_fix_parallel=True``)
     ``DisplacementControl`` / ``DistributedDisplacementControl`` ->
     ``ParallelDisplacementControl`` and ``RCM``/``Plain`` -> ``ParallelRCM``/``ParallelPlain``.
   * Warns/raises if serial linear solvers (``UmfPack``, ``BandGeneral``, ...)
     are selected when ``np > 1`` instead of ``Mumps`` or ``MPIDiagonal``.
   * Validates ASCII-only paths on ``recorder("mpco", ...)``.

Any unwrapped ``ops.*`` command delegates transparently via ``__getattr__``.
"""

from __future__ import annotations

import warnings
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .mpco import validate_ascii_path


class SafeModelError(RuntimeError):
    """Raised by :class:`SafeModel` in ``strict=True`` mode on unsafe OpenSees usage."""


_SERIAL_ONLY_SYSTEMS = frozenset((
    "UmfPack", "BandGen", "BandGeneral", "BandSPD", "ProfileSPD",
    "SuperLU", "FullGeneral", "SparseSYM", "Diagonal",
))

_INCOMPATIBLE_PENALTY_EIGEN_SOLVERS = frozenset((
    "-fullGenLapack", "fullGenLapack",
    "-symmBandLapack", "symmBandLapack",
))


class SafeModel:
    """Drop-in safety wrapper over ``openseespy.opensees``.

    Parameters
    ----------
    ops : module
        The ``openseespy.opensees`` module.
    strict : bool
        If True (default), unsafe calls raise :class:`SafeModelError`.
        If False, emit ``UserWarning`` and continue.
    auto_fix_parallel : bool
        If True, automatically upgrade ``DisplacementControl`` ->
        ``ParallelDisplacementControl`` and ``RCM``/``Plain`` -> ``ParallelRCM``/``ParallelPlain``
        when running in MPI (``np > 1``).
    _force_np : int, optional
        Internal override for unit-testing MPI guard logic on a single core.
    """

    def __init__(
        self,
        ops: Any,
        *,
        strict: bool = True,
        auto_fix_parallel: bool = False,
        _force_np: Optional[int] = None,
    ) -> None:
        self.ops = ops
        self.strict = bool(strict)
        self.auto_fix_parallel = bool(auto_fix_parallel)
        self._force_np = _force_np
        self._reset_tracking()

    def _reset_tracking(self) -> None:
        self._ndm: Optional[int] = None
        self._ndf: Optional[int] = None
        self._nodes: Set[int] = set()
        self._elements: Set[int] = set()
        self._patterns: Dict[int, str] = {}
        self._active_plain_pattern: Optional[int] = None
        # MP constraint graph: constrained_node -> list of retained_nodes
        self._mp_retained_of: Dict[int, List[int]] = {}
        self._mp_retained_nodes: Set[int] = set()
        self._mp_constrained_nodes: Set[int] = set()
        self._active_constraints: Optional[str] = None
        self._active_numberer: Optional[str] = None
        self._active_system: Optional[str] = None
        self._partitioned: bool = False

    def _get_np(self) -> int:
        if self._force_np is not None:
            return int(self._force_np)
        try:
            return max(1, int(self.ops.getNP()))
        except Exception:
            return 1

    def _get_pid(self) -> int:
        try:
            return int(self.ops.getPID())
        except Exception:
            return 0

    def _flag(self, message: str) -> None:
        if self.strict:
            raise SafeModelError(message)
        if self._get_pid() == 0:
            warnings.warn(message, UserWarning, stacklevel=3)

    # ------------------------------------------------------------------
    # Model lifecycle
    # ------------------------------------------------------------------

    def wipe(self) -> None:
        self.ops.wipe()
        self._reset_tracking()

    def wipeAnalysis(self) -> None:
        self.ops.wipeAnalysis()
        self._active_constraints = None
        self._active_numberer = None
        self._active_system = None

    def model(self, model_type: str = "basic", *args: Any, ndm: Optional[int] = None, ndf: Optional[int] = None) -> None:
        """Supports both ``m.model('basic', '-ndm', 3, '-ndf', 6)`` and Xara-style ``m.model(ndm=3, ndf=6)``."""
        call_args = list(args)
        if ndm is not None:
            call_args.extend(["-ndm", int(ndm)])
            self._ndm = int(ndm)
        if ndf is not None:
            call_args.extend(["-ndf", int(ndf)])
            self._ndf = int(ndf)
        # Also parse positional '-ndm' / '-ndf'
        for i, tok in enumerate(call_args[:-1]):
            if tok == "-ndm":
                self._ndm = int(call_args[i + 1])
            elif tok == "-ndf":
                self._ndf = int(call_args[i + 1])
        self.ops.model(model_type, *call_args)

    def node(self, tag: int, *args: Any) -> None:
        self._nodes.add(int(tag))
        self.ops.node(tag, *args)

    def element(self, ele_type: str, tag: int, *args: Any) -> None:
        self._elements.add(int(tag))
        self.ops.element(ele_type, tag, *args)

    # ------------------------------------------------------------------
    # Multi-point constraints & Issue #1443 chain detection
    # ------------------------------------------------------------------

    def _record_mp(self, r_node: int, c_node: int) -> None:
        r, c = int(r_node), int(c_node)
        self._mp_retained_nodes.add(r)
        self._mp_constrained_nodes.add(c)
        self._mp_retained_of.setdefault(c, []).append(r)

    def equalDOF(self, r_node: int, c_node: int, *dofs: int) -> None:
        self._record_mp(r_node, c_node)
        self.ops.equalDOF(r_node, c_node, *dofs)

    def rigidLink(self, link_type: str, r_node: int, c_node: int) -> None:
        self._record_mp(r_node, c_node)
        self.ops.rigidLink(link_type, r_node, c_node)

    def rigidDiaphragm(self, perp_dirn: int, r_node: int, *c_nodes: int) -> None:
        for c in c_nodes:
            self._record_mp(r_node, c)
        self.ops.rigidDiaphragm(perp_dirn, r_node, *c_nodes)

    def detect_mp_chains(self) -> List[Tuple[int, int, int, bool]]:
        """Return all 2-hop MP chains ``(root, mid, leaf, reversed_tag_order)``.

        ``reversed_tag_order`` is True when ``leaf < mid`` (the exact condition
        under which ``TransformationConstraintHandler`` silently drops ``leaf``'s mass).
        """
        chains: List[Tuple[int, int, int, bool]] = []
        overlap = self._mp_retained_nodes.intersection(self._mp_constrained_nodes)
        for mid in sorted(overlap):
            roots = self._mp_retained_of.get(mid, [])
            for leaf, rets in self._mp_retained_of.items():
                if mid in rets:
                    for root in roots:
                        chains.append((root, mid, leaf, leaf < mid))
        return chains

    # ------------------------------------------------------------------
    # Patterns & explicit pattern= checks (Xara style)
    # ------------------------------------------------------------------

    def pattern(self, pattern_type: str, tag: int, *args: Any) -> None:
        ptag = int(tag)
        self._patterns[ptag] = str(pattern_type)
        if str(pattern_type) == "Plain":
            self._active_plain_pattern = ptag
        self.ops.pattern(pattern_type, tag, *args)

    def _verify_pattern(self, pattern: Optional[int], cmd: str) -> None:
        if pattern is None:
            if self._active_plain_pattern is None:
                self._flag(f"{cmd}() called with no active Plain load pattern.")
            return
        ptag = int(pattern)
        if ptag not in self._patterns:
            self._flag(f"{cmd}(..., pattern={ptag}) references undefined load pattern {ptag}.")
        elif self._patterns[ptag] != "Plain":
            self._flag(
                f"{cmd}(..., pattern={ptag}) targets pattern {ptag} of type "
                f"'{self._patterns[ptag]}' (expected 'Plain')."
            )
        elif self._active_plain_pattern != ptag:
            self._flag(
                f"{cmd}(..., pattern={ptag}) cannot attach to pattern {ptag} because "
                f"OpenSees attaches loads only to the most recently created Plain pattern "
                f"(currently {self._active_plain_pattern})."
            )

    def load(self, node_tag: int, *load_values: float, pattern: Optional[int] = None) -> None:
        self._verify_pattern(pattern, "load")
        self.ops.load(node_tag, *load_values)

    def eleLoad(self, *args: Any, pattern: Optional[int] = None) -> None:
        self._verify_pattern(pattern, "eleLoad")
        self.ops.eleLoad(*args)

    def sp(self, node_tag: int, dof: int, *dof_values: float, pattern: Optional[int] = None) -> None:
        self._verify_pattern(pattern, "sp")
        self.ops.sp(node_tag, dof, *dof_values)

    # ------------------------------------------------------------------
    # Constraints, Numberer, System, Integrator, Eigen & Partition guards
    # ------------------------------------------------------------------

    def constraints(self, handler_type: str, *args: Any) -> None:
        htype = str(handler_type)
        if htype == "Transformation":
            chains = self.detect_mp_chains()
            if chains:
                sample = chains[0]
                self._flag(
                    f"Chained MP constraints detected ({len(chains)} chain(s), e.g. "
                    f"{sample[0]} -> {sample[1]} -> {sample[2]}) with constraints('Transformation'). "
                    f"This violates TransformationConstraintHandler's single-level rule and silently "
                    f"drops nodal mass when leaf_tag < mid_tag (OpenSees Issue #1443). "
                    f"Fix: use star topology OR constraints('Auto', '-autoPenalty', 6.0)."
                )
        self._active_constraints = htype
        self.ops.constraints(handler_type, *args)

    def eigen(self, *args: Any) -> List[float]:
        solver_flag = str(args[0]) if len(args) >= 2 and isinstance(args[0], str) else None
        chains = self.detect_mp_chains()

        if self._active_constraints is None and chains:
            self._flag(
                "eigen() called without setting constraints() while chained MP constraints exist. "
                "OpenSees will silently fall back to TransformationConstraintHandler (Issue #1443). "
                "Call m.constraints('Auto', '-autoPenalty', 6.0) BEFORE m.eigen(n)."
            )

        if self._active_constraints in ("Auto", "Penalty"):
            if solver_flag in _INCOMPATIBLE_PENALTY_EIGEN_SOLVERS:
                self._flag(
                    f"eigen('{solver_flag}', ...) is incompatible with constraints('{self._active_constraints}'): "
                    f"PenaltyMP_FE::getTangent() adds alpha*C^T*C to both K and M, producing "
                    f"spurious modes at lambda=1.0 (T=6.2832 s) or solver errors. "
                    f"Use default m.eigen(num_modes) (-genBandArpack) instead."
                )

        return self.ops.eigen(*args)

    def partition(self, *args: Any) -> None:
        if self._partitioned:
            self._flag("partition() called more than once on the same domain.")
            return
        self._partitioned = True
        self.ops.partition(*args)

    def numberer(self, numberer_type: str, *args: Any) -> None:
        ntype = str(numberer_type)
        if self._get_np() > 1 and ntype in ("RCM", "Plain"):
            upgraded = f"Parallel{ntype}"
            if self.auto_fix_parallel:
                ntype = upgraded
            else:
                self._flag(
                    f"Serial numberer('{ntype}') selected in parallel MPI run (np={self._get_np()}). "
                    f"Use numberer('{upgraded}') instead (or pass auto_fix_parallel=True)."
                )
        self._active_numberer = ntype
        self.ops.numberer(ntype, *args)

    def system(self, system_type: str, *args: Any) -> None:
        stype = str(system_type)
        if self._get_np() > 1 and stype in _SERIAL_ONLY_SYSTEMS:
            self._flag(
                f"Serial system('{stype}') selected in parallel MPI run (np={self._get_np()}). "
                f"Use system('Mumps', '-ICNTL14', 80) for implicit or system('MPIDiagonal') for explicit analysis."
            )
        self._active_system = stype
        self.ops.system(stype, *args)

    def integrator(self, int_type: str, *args: Any) -> None:
        itype = str(int_type)
        if self._get_np() > 1 and itype in ("DisplacementControl", "DistributedDisplacementControl"):
            if self.auto_fix_parallel:
                itype = "ParallelDisplacementControl"
            else:
                self._flag(
                    f"integrator('{itype}') is not valid for OpenSeesPy-MP (_PARALLEL_INTERPRETERS, "
                    f"np={self._get_np()}). Use integrator('ParallelDisplacementControl', ...) instead."
                )
        self.ops.integrator(itype, *args)

    def recorder(self, rec_type: str, *args: Any) -> Any:
        if str(rec_type).lower() == "mpco" and args:
            validate_ascii_path(str(args[0]))
            if self._get_np() > 1 and "-sync" not in args:
                if self._get_pid() == 0:
                    warnings.warn(
                        "Parallel MPCORecorder created without '-sync'. Consider passing '-sync' "
                        "(or using opensees_stko.add_mpco_recorder) to keep MODEL_STAGE synchronized.",
                        UserWarning,
                        stacklevel=2,
                    )
        return self.ops.recorder(rec_type, *args)

    # ------------------------------------------------------------------
    # Diagnostics & transparent delegation
    # ------------------------------------------------------------------

    def diagnostics(self) -> Dict[str, Any]:
        """Return a structured summary of tracked model state and potential issues."""
        chains = self.detect_mp_chains()
        return {
            "ndm": self._ndm,
            "ndf": self._ndf,
            "num_nodes_tracked": len(self._nodes),
            "num_elements_tracked": len(self._elements),
            "patterns": dict(self._patterns),
            "active_plain_pattern": self._active_plain_pattern,
            "mp_chains": chains,
            "mp_chains_with_reversed_tags": [c for c in chains if c[3]],
            "active_constraints": self._active_constraints,
            "active_numberer": self._active_numberer,
            "active_system": self._active_system,
            "partitioned": self._partitioned,
            "pid": self._get_pid(),
            "np": self._get_np(),
        }

    def __getattr__(self, name: str) -> Any:
        return getattr(self.ops, name)
