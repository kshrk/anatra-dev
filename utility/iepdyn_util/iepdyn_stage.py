#!/usr/bin/env python3
"""
Staged sampling of IEPDYN segments with AMBER (pmemd).

Every state j is sampled by short unbiased MD segments ("segments") that are
started either

  equilibrium : from snapshots of an equilibrium (e.g. flat-bottom restrained)
                run in state j (with their velocities if the trajectory has
                them, otherwise new Maxwell-Boltzmann velocities)
  entries     : from the entry points into j found in the segments of state
                j-1 (coordinates AND velocities at the first saved frame after
                the crossing j-1 -> j; irest = 1, ntx = 5)

In both cases, several starting points (--batch-eq / --batch) are run in one
pmemd job: they are given to transcount as crdfile_list (update_conf =
.true., term_cond = COUNT, ntrans_max = # of points), which reads the
coordinates (and velocities) of the next point after each exit, so that
every segment starts from a different structure.

States given by --eq-states use "equilibrium"; all other states use
"entries".  Stages therefore have to be run in increasing order of j for the
"entries" states (stage j needs the entry points written by stage j-1).

After each segment, the CV time series is scanned for outward entries
j -> j+1, and a restart file (coordinates + velocities) is written for each
of them with cpptraj into <workdir>/entries/state<j+1>/.

Subcommands
-----------
  eqlist   list candidate frames of equilibrium runs that lie in each state
  run      run (part of) the segments of one stage (fixed number --nseg)
  auto     run stages with an adaptive number of segments (see below)
  status   print the segment counts of all stages (also in progress.txt)
  collect  write the file list and f_unperturbed_id for IEPDYN

Adaptive number of segments (auto)
----------------------------------
Each segment of stage j first leaves j into j+1 ("up") or j-1 ("down"), and
ends in j+2 ("plus"), in j-2 ("minus"), or at nstlim ("censored").  "auto"
runs the stages in increasing order; in each stage, jobs (--batch /
--batch-eq starting points) are added until (--count visit, default)

    seg_up >= --nmin  and  seg_down >= --nmin   (seg_down only for j >= 2;
                                                 --require plus: seg_up only)

where seg_up / seg_down = number of segments in which state j (any visit of
it, also re-entries, as used by IEPDYN) was left at least once into j+1 / j-1.
--count exit counts only the first exit of each segment (first_up /
first_down), --count end the segment ends (plus / minus, minus only for
j >= 3).  The branch j+1 -> j+2 is sampled by stage j+1, so counting the
exits from j is enough.  The criterion only decides when to stop adding
jobs; the IEPDYN analysis uses all visits in any case.
    and N >= --n0 (--n0-eq for eq-states),  or  N >= --nmax
                                              (N: # of segments of the stage)

Starting points are drawn without replacement (equilibrium frames from
--eqlist, entry points from entries/state<j>).  If fewer than --batch unused
entry points into j are left, jobs of stage j-1 are added first (recursively),
so the stock of entry points grows as needed.  With --max-reuse m > 1, an
entry point may start up to m segments (same coordinates and velocities, new
random numbers of the thermostat, as the trials of forward flux sampling);
points are reused before stage j-1 is extended, least used first.  Segments
from the same point are correlated, so the number of distinct points still
limits the precision.  All segments that were started
are used (a job is never cut short because the target was reached).  If stage
j-1 has reached --nmax, a smaller job is run with the remaining points.
For the last stage (j+1 = last state), "plus" means that the segment entered
the last state.

Bookkeeping is kept in the job directories (sources.txt: starting points,
DONE: finished), so "auto" can be restarted with the same command after an
interruption: unfinished jobs are run again with the same starting points
(their old entry points are removed first).  "run" and "auto" can be mixed
in the same workdir.  The jobs of "auto" are run one after another by one
process, but several processes (identical SLURM jobs) can share a workdir:
a job directory being run has a WORKING lock (WORKING/info: host, pid,
SLURM job id; WORKING/heartbeat touched every minute), the others skip it
and take the next job; stage j starts when no job of stage j-1 is running.
A lock without heartbeat for --stale minutes (crashed process) is taken
over and the job is run again.

Since the number of segments differs between states, analyse the data with
the group mixing of IEPDYN (use_weight_for_Kijk = .true.: kernels normalised
in each group, then mixed), not with kernels pooled over all segments, whose
result depends on the numbers of segments per state.

Production template (--prod-template)
-------------------------------------
The following placeholders are replaced:

  {cv}     CV time-series file written by the MD (lines: "time-or-step  CV")
  {r0}     lower stop boundary  (lower bound of state j-1; with --stop-low j:s,
           upper bound of state s)
  {r1}     upper stop boundary  (upper bound of state j+1, at most --rmax)
  {lo} {up}  bounds of state j (e.g. for a flat-bottom restraint)
  {irest}  1 if the first structure of the job has velocities, otherwise 0
  {ntx}    5 if the first structure of the job has velocities, otherwise 1
  {ig}     random seed (-1 unless --ig is given)
  {term_cond}    COUNT
  {ntrans_max}   the number of structures of the job
  {update_conf}  .true.
  {crdfile_list} list of the structures of the job (starts.list)
  {nstlim}       --nstlim-eq / --nstlim-entry (upper limit of the whole job)

The trajectory must contain velocities (ioutfm = 1, ntwv = -1), and the
trajectory and the CV must be written at the same interval (ntwx =
cv_out_period): every CV record corresponds to one trajectory frame.
(iepdyn_interior.py also accepts ntwx = n * cv_out_period and no velocities.)  If the
CV file has extra leading records (e.g. one at step 0, which is not in the
trajectory), give their number with --cv-offset.  Please check this
correspondence once, e.g. by comparing the CV computed by cpptraj for a few
frames with cv.dat.

Equilibrium starts may use their own template (--prod-template-eq), e.g. with
a flat-bottom restraint on state j ({lo}, {up}; nmropt = 1) during the first
equil_nstep steps of every structure.  transcount writes no CV record in
these steps, while the trajectory has frames there; equil_nstep and ntwx are
read from the MD input, and these frames are skipped (checked with the
number of frames).  Equilibrium starting points can be frames of
trajectories ("state nc frame") or restart files ("state rst7"; eqlist with
lines "state pattern", e.g. "1 ../03_gen_init/50/04_random/0001/*.inpcrd").

To save disk space, --stride-nc N keeps frames N, 2N, 3N, ... of prod.nc
after the entry points have been extracted (N is a number of frames, not of
time steps; N = 1 keeps all frames).  --delete-nc removes prod.nc instead.

To split a stage over several jobs, run it once with --plan-only, then run
the jobs with --seg-range.

Restarted runs (#SPLIT)
-----------------------
The CV file of a job contains one sub-segment per structure of the list,
separated by #SPLIT.  cv_used.dat (used by "collect") is this file; for entry
starts, the entry history (<rst7>.hist) of each point is put in front of its
sub-segment.
Trajectory frames are matched to CV records by their order (frames and
records are written at the same steps, also across the restarts); the
number of frames is checked (NetCDF header).  This requires
the transcount version that reads velocities from crdfile_list.

Examples
--------
  # 1. equilibrium frames: "state nc cvfile" per line in eqruns.txt
  iepdyn_stage.py eqlist --states statedef.dat --eqruns eqruns.txt \\
      --out eqlist.txt

  # 2. stages (states 1-3 from equilibrium, 4- from entries)
  for j in 1 2 3 4 5 6 7 8 9 10 11; do
    iepdyn_stage.py run --stage $j --nseg 250 --batch-eq 10 --batch 50 --eq-states 1-3 \\
        --states statedef.dat --eqlist eqlist.txt \\
        --prod-template prod.in.tmpl --prmtop system.prmtop --workdir run
  done

  # 2'. or all stages with an adaptive number of segments
  iepdyn_stage.py auto --stages 1-11 --nmin 10 --nmax 1000 --batch-eq 10 --batch 50 \
      --eq-states 1-3 --states statedef.dat --eqlist eqlist.txt \
      --prod-template prod.in.tmpl --prmtop system.prmtop --workdir run
  iepdyn_stage.py status --eq-states 1-3 --states statedef.dat --eqlist eqlist.txt \
      --workdir run --nmin 10

  # 3. IEPDYN input
  iepdyn_stage.py collect --workdir run --eq-states 1-3
"""

import argparse
from collections import Counter
import math
import re
import os
import random
import json
import shutil
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path


# ==========================================================
# Utility
# ==========================================================

def run_command(cmd, cwd=None, log=None):
    print(f"\n>>> {cmd}\n", flush=True)
    if log is None:
        subprocess.run(cmd, shell=True, check=True, cwd=cwd)
    else:
        with open(log, "w") as f:
            subprocess.run(cmd, shell=True, check=True, cwd=cwd,
                           stdout=f, stderr=subprocess.STDOUT)


def parse_ids(text):
    """'1-3,5' -> {1, 2, 3, 5}"""
    ids = set()
    for tok in str(text).replace(" ", ",").split(","):
        if not tok:
            continue
        if "-" in tok:
            a, b = tok.split("-")
            ids.update(range(int(a), int(b) + 1))
        else:
            ids.add(int(tok))
    return ids


def read_states(fname):
    """Lines 'lower upper [...]' -> list of (lower, upper); state j = index + 1."""
    st = []
    with open(fname) as f:
        for line in f:
            c = line.split()
            if len(c) < 2 or c[0].startswith("#"):
                continue
            st.append((float(c[0]), float(c[1])))
    return st


def state_of(x, states):
    for j, (lo, up) in enumerate(states, start=1):
        if lo <= x < up:
            return j
    return 0


def read_cv(fname):
    """CV values in record order (all sub-segments, '#' lines skipped)."""
    return [x for seg in read_cv_segments(fname) for _, x in seg]


def read_cv_segments(fname):
    """Sub-segments separated by '#SPLIT' lines; each a list of (first column, CV).
    (term_cond = "TIME" of transcount restarts the run from the initial structure
    when the CV leaves cv_range and separates the runs by #SPLIT.)"""
    segs, cur = [], []
    with open(fname) as f:
        for line in f:
            s = line.strip()
            if s.startswith("#SPLIT"):
                if cur:
                    segs.append(cur)
                cur = []
                continue
            if not s or s.startswith("#"):
                continue
            c = s.split()
            if len(c) < 2:
                continue
            cur.append((float(c[0]), float(c[1])))
    if cur:
        segs.append(cur)
    return segs


def nc_nframes(nc):
    """Number of frames of an AMBER NetCDF trajectory, or None if unknown.
    Only the header is read (the number of records of the classic / 64-bit
    offset format); the whole file is never loaded into memory."""
    try:
        with open(nc, "rb") as f:
            head = f.read(8)
        if head[:3] == b"CDF" and head[3] in (1, 2, 5):
            if head[3] == 5:                                  # CDF-5: 8-byte numrecs
                with open(nc, "rb") as f:
                    f.seek(4)
                    n = int.from_bytes(f.read(8), "big")
            else:
                n = int.from_bytes(head[4:8], "big")
            if n not in (0xFFFFFFFF, 0xFFFFFFFFFFFFFFFF):     # not "streaming"
                return n
        from scipy.io import netcdf_file                       # fallback (memory-mapped)
        with netcdf_file(str(nc), "r", mmap=True) as f:
            n = int(f.variables["time"].shape[0])
        return n
    except Exception as e:
        print(f"Warning: cannot read the number of frames of {nc} ({e}); "
              f"frames are matched by record order without a check", flush=True)
        return None


# ==========================================================
# cpptraj
# ==========================================================

def make_restart(cpptraj, prmtop, nc, iframe, rst7, workdir):
    """Write frame iframe (1-based) of nc to an AMBER restart with cpptraj.
    Velocities are written if the trajectory contains them."""
    inp = Path(workdir) / f"cpptraj_{Path(rst7).stem}.in"
    inp.write_text(
        f"parm {prmtop}\n"
        f"trajin {nc} {iframe} {iframe}\n"
        f"trajout {rst7} restart\n"
        f"run\n"
        f"quit\n"
    )
    run_command(f"{cpptraj} -i {inp}", cwd=workdir,
                log=Path(workdir) / f"cpptraj_{Path(rst7).stem}.log")


def thin_trajectory(cpptraj, prmtop, nc, stride, workdir):
    """Keep frames stride, 2*stride, 3*stride, ... of nc (in place)."""
    nfr = nc_nframes(nc)
    if nfr is not None and nfr < stride:
        print(f"Note: {nc} has {nfr} (< {stride}) frames; no frame is kept", flush=True)
        Path(nc).unlink()
        return
    tmp = Path(workdir) / "prod_thin.nc"
    inp = Path(workdir) / "cpptraj_thin.in"
    inp.write_text(
        f"parm {prmtop}\n"
        f"trajin {nc} {stride} last {stride}\n"
        f"trajout {tmp} netcdf\n"
        f"run\n"
        f"quit\n"
    )
    run_command(f"{cpptraj} -i {inp}", cwd=workdir, log=Path(workdir) / "cpptraj_thin.log")
    if not tmp.exists() or tmp.stat().st_size == 0:
        sys.exit(f"Error: thinning of {nc} failed (see {workdir}/cpptraj_thin.log)")
    tmp.replace(nc)


def check_restart(rst7, need_velocity):
    """Return True if rst7 contains (non-zero) velocities.  Exit on error if
    velocities are required but missing."""
    lines = Path(rst7).read_text().splitlines()
    natom = int(lines[1].split()[0])
    ncl = math.ceil(natom * 3 / 6)
    body = lines[2:]
    has_vel = len(body) >= 2 * ncl
    if has_vel:
        vel = " ".join(body[ncl:2 * ncl]).split()
        has_vel = any(abs(float(v)) > 0.0 for v in vel[:3000])
    if need_velocity and not has_vel:
        sys.exit(f"Error: {rst7} has no velocities. Check ntwv = -1 and ioutfm = 1 "
                 f"in the production template.")
    return has_vel


# ==========================================================
# Template
# ==========================================================

def write_input(template, out, cv, r0, r1, irest, ntx, ig, term_cond, ntrans_max,
                update_conf, crdfile_list, nstlim, lo, up):
    text = Path(template).read_text()
    for key, val in (("{cv}", cv), ("{r0}", r0), ("{r1}", r1), ("{lo}", lo), ("{up}", up),
                     ("{irest}", irest), ("{ntx}", ntx), ("{ig}", ig),
                     ("{term_cond}", term_cond), ("{ntrans_max}", ntrans_max),
                     ("{update_conf}", update_conf), ("{crdfile_list}", crdfile_list),
                     ("{nstlim}", nstlim)):
        text = text.replace(key, str(val))
    Path(out).write_text(text)


# ==========================================================
# Paths
# ==========================================================

def stage_dir(workdir, j):
    return Path(workdir) / f"state{j:04d}"


def entry_dir(workdir, j):
    return Path(workdir) / "entries" / f"state{j:04d}"


# ==========================================================
# eqlist
# ==========================================================

def cmd_eqlist(args):
    """eqruns: lines 'state nc cvfile' (one equilibrium run each) or
    'state pattern' (restart files, e.g. .../0001/*.inpcrd, shell pattern).
    Output: lines 'state nc frame' for frames whose CV is in the state, or
    'state rst7' for restart files (taken as they are; their CV is not checked)."""
    import glob
    states = read_states(args.states)
    nout = 0
    with open(args.out, "w") as fo:
        for line in open(args.eqruns):
            c = line.split()
            if len(c) < 2 or c[0].startswith("#"):
                continue
            if len(c) == 2:
                files = sorted(glob.glob(os.path.expanduser(c[1])))
                if not files:
                    sys.exit(f"Error: no files match {c[1]}")
                for f in files:
                    fo.write(f"{int(c[0])} {Path(f).resolve()}\n")
                    nout += 1
                continue
            j, nc, cvf = int(c[0]), str(Path(c[1]).resolve()), c[2]
            cv = read_cv(cvf)
            for k in range(1, len(cv) - args.cv_offset + 1):     # frame k <-> record k
                if state_of(cv[k + args.cv_offset - 1], states) == j:
                    fo.write(f"{j} {nc} {k}\n")
                    nout += 1
    print(f"Wrote {nout} starting points to {args.out}")


# ==========================================================
# run
# ==========================================================

def eq_candidates(eqlist, j):
    """Equilibrium starting points of state j in eqlist:
    ('eq', (nc, frame)) for lines 'state nc frame', ('eq', rst7) for 'state rst7'."""
    cand = []
    for line in open(eqlist):
        c = line.split()
        if len(c) < 2 or c[0].startswith("#") or int(c[0]) != j:
            continue
        cand.append(("eq", (c[1], int(c[2]))) if len(c) >= 3 else ("eq", c[1]))
    return cand


def starting_points(args, j, eq_states, rng):
    """List of (kind, source) for the segments of stage j.
    kind = 'eq'    : source = (nc, frame) or restart file
    kind = 'entry' : source = rst7 path"""
    if j in eq_states:
        cand = eq_candidates(args.eqlist, j)
        if not cand:
            sys.exit(f"Error: no equilibrium frames for state {j} in {args.eqlist}")
    else:
        cand = [("entry", str(p)) for p in sorted(entry_dir(args.workdir, j).glob("*.rst7"))]
        if not cand:
            sys.exit(f"Error: no entry points into state {j}. Run stage {j - 1} first.")
    if len(cand) >= args.nseg:
        pick = rng.sample(cand, args.nseg)
    else:
        print(f"Warning: only {len(cand)} starting points for {args.nseg} segments of "
              f"state {j}; points are reused (more segments in stage {j - 1} are recommended).")
        pick = cand + [rng.choice(cand) for _ in range(args.nseg - len(cand))]
    return pick


def equil_frames(prodin):
    """(equil_nstep, ntwx, cv_out_period) of the MD input: with equil_nstep >
    0, transcount writes no CV record in the first equil_nstep steps of every
    structure of the list, while the trajectory has frames there."""
    txt = Path(prodin).read_text()
    def get(key):
        m = re.search(rf"(?im)^[^!]*\b{key}\s*=\s*(-?\d+)", txt)
        return int(m.group(1)) if m else 0
    return get("equil_nstep"), get("ntwx"), get("cv_out_period")


def frame_mapper(args, segs_raw, nc, skip=(0, 0)):
    """Function: (sub-segment index, record index in it) -> trajectory frame.

    Trajectory frames and CV records are written at the same steps, also
    across the restarts of transcount (#SPLIT), so the r-th CV record
    corresponds to frame r - cv_offset.  If equil_nstep > 0 (restrained
    equilibration of every structure, no CV records), every sub-segment is
    preceded by K frames of the equilibration, K = equil_nstep/ntwx - 1
    (or equil_nstep/ntwx).  This is checked with the number of frames when
    the number of frames is known (NetCDF header)."""
    neq, ntwx = skip[:2]
    cvp = skip[2] if len(skip) > 2 else 0
    if cvp > 0 and ntwx > 0 and ntwx != cvp:
        return frame_mapper_sparse(args, segs_raw, nc, neq, ntwx, cvp)
    nsub = len(segs_raw)
    nrec = sum(len(sg) for sg in segs_raw)
    nfr = nc_nframes(nc)
    if neq > 0:
        if ntwx <= 0:
            sys.exit("Error: equil_nstep > 0 but ntwx is not found in the MD input")
        cands = [neq // ntwx - 1, neq // ntwx]
    else:
        cands = [0]
    K = cands[0]
    if nfr is not None:
        ok = [k for k in cands
              if 0 <= nfr - (nrec - args.cv_offset) - nsub * k <= k]   # (last structure may stop in its equilibration)
        if not ok:
            sys.exit(f"Error: {nc} has {nfr} frames but the CV file has {nrec} records in "
                     f"{nsub} sub-segments (cv_offset {args.cv_offset}, equilibration "
                     f"frames per structure tried: {cands}); ntwx and cv_out_period must be equal")
        K = ok[0]
    base = [0]
    for sg in segs_raw:
        base.append(base[-1] + K + len(sg))

    def frame(k, m):
        f = base[k] + K + m + 1 - args.cv_offset
        return f if f >= 1 else None
    return frame


def frame_mapper_sparse(args, segs_raw, nc, neq, ntwx, cvp):
    """frame_mapper for ntwx = n * cv_out_period (n > 1): only every n-th CV
    record has a trajectory frame.

    The step counter of pmemd/transcount starts again from 0 for every
    structure of the list, so in every sub-segment the frames are written at
    the steps i*ntwx (i = 1, 2, ...) and the m-th CV record (m = 0, 1, ...)
    is written at the step s_m = s_0 + m*cv_out_period, s_0 = cv_out_period
    (equil_nstep = 0) or equil_nstep.  Record m has the frame s_m/ntwx (+ d)
    of its sub-segment if s_m is a multiple of ntwx, otherwise none (None).
    d = 0 or 1 (with equil_nstep > 0, as K in frame_mapper) is checked with
    the number of frames."""
    if ntwx % cvp != 0:
        sys.exit(f"Error: ntwx ({ntwx}) must be a multiple of cv_out_period ({cvp})")
    if args.cv_offset != 0:
        sys.exit("Error: --cv-offset is not supported with ntwx != cv_out_period")
    if neq > 0 and neq % cvp != 0:
        sys.exit(f"Error: equil_nstep ({neq}) must be a multiple of cv_out_period ({cvp})")
    s0 = neq if neq > 0 else cvp
    nfr = nc_nframes(nc)
    # frames of sub-segment k with L records: steps ntwx ... (last step), i.e.
    # floor(s_last / ntwx); the last structure may stop in its equilibration
    # (frames without records): up to neq/ntwx (+ d) more frames.
    def nframes(L, d):
        return (s0 + (L - 1) * cvp) // ntwx + d if L > 0 else 0
    cands = [0, 1] if neq > 0 else [0]
    d = cands[0]
    if nfr is not None:
        ok = []
        for dd in cands:
            tot = sum(nframes(len(sg), dd) for sg in segs_raw)
            if 0 <= nfr - tot <= neq // ntwx + dd:
                ok.append(dd)
        if not ok:
            sys.exit(f"Error: {nc} has {nfr} frames, which does not match the CV file "
                     f"({sum(len(sg) for sg in segs_raw)} records in {len(segs_raw)} "
                     f"sub-segments, ntwx {ntwx}, cv_out_period {cvp}, equil_nstep {neq})")
        d = ok[0]
    base = [0]
    for sg in segs_raw:
        base.append(base[-1] + nframes(len(sg), d))

    def frame(k, m):
        s = s0 + m * cvp
        if s % ntwx != 0:
            return None
        return base[k] + s // ntwx + d
    return frame


def extract_entries(args, j, segdir, states, nc, nsub=None, prefixes=None, skip=(0, 0)):
    """Write restarts for every outward entry j -> j+1 in the run.

    nsub     : use only the first nsub sub-segments (#SPLIT)
    prefixes : CV records put in front of each sub-segment (history of the
               entry each sub-segment started from); not in the trajectory.
    For each entry, the CV records from the one before the entry to the saved
    frame are written to <rst7>.hist."""
    segs_raw = read_cv_segments(segdir / "cv.dat")
    frame = frame_mapper(args, segs_raw, nc, skip)
    if nsub is not None:
        segs_raw = segs_raw[:nsub]
    edir = entry_dir(args.workdir, j + 1)
    edir.mkdir(parents=True, exist_ok=True)
    nent = 0
    for k, raw in enumerate(segs_raw):
        pre = list(prefixes[k]) if prefixes else []
        seg = pre + raw
        off = len(pre)
        s = [state_of(x, states) for _, x in seg]
        for n in range(1, len(s)):
            if s[n] in (j - 2, j + 2):                   # end of the (sub-)segment
                break
            if not (s[n] == j + 1 and s[n - 1] == j):
                continue
            # first saved frame at/after the entry
            iframe = None
            for m in range(max(n, off), len(s)):
                if s[m] != j + 1:
                    break                                # left j+1 before a frame was saved
                f = frame(k, m - off)
                if f is not None:
                    iframe, iframe_rec = f, m
                    break
            if iframe is None:
                continue
            rst7 = edir / f"{segdir.parent.name}_{segdir.name}_f{iframe:07d}.rst7"
            make_restart(args.cpptraj, segdir / "system.prmtop", nc, iframe, rst7, segdir)
            check_restart(rst7, need_velocity=True)
            # history: record before the entry ... record of the saved frame
            with open(str(rst7) + ".hist", "w") as f:
                for t, x in seg[n - 1:iframe_rec + 1]:
                    f.write(f"{t} {x}\n")
            nent += 1
    return nent


def read_hist(rst7):
    """CV records before an entry start (<rst7>.hist), or [] with a warning."""
    hist = Path(str(rst7) + ".hist")
    if not hist.exists():
        print(f"Warning: {hist} not found; the start is not counted as an entry", flush=True)
        return []
    return [tuple(map(float, l.split()[:2])) for l in hist.read_text().splitlines() if l.strip()]


def write_cv(fname, segs):
    with open(fname, "w") as f:
        for k, seg in enumerate(segs):
            if k > 0:
                f.write("#SPLIT\n")
            for t, x in seg:
                f.write(f"{t:12.0f} {x:16.10f}\n" if float(t).is_integer() else f"{t} {x}\n")


RMAX = None
STOP_CORE = 0.0      # --stop-core: stop boundaries moved into the cores of j-2 / j+2
STOP_LOW = {}        # stage j -> state whose entry ends the segments of j (--stop-low)


def stop_bounds(states, j):
    """Segments of stage j end when the CV goes below r0 (into j-2, or into
    the state given by --stop-low) or reaches r1 (into j+2); r1 is at most
    --rmax.  With --stop-core DELTA the bounds are moved by DELTA into the
    cores of these states (core assignment, collect --core DELTA)."""
    if j in STOP_LOW:
        r0 = states[STOP_LOW[j] - 1][1] - STOP_CORE   # upper bound (of the core) of that state
    else:
        r0 = states[j - 2][0] - STOP_CORE if j >= 2 else states[0][0]
    r1 = states[j][1] + STOP_CORE if j < len(states) else states[-1][1]
    if RMAX is not None:
        r1 = min(r1, RMAX)
    return r0, r1


def set_stop_low(text):
    STOP_LOW.clear()
    for tok in filter(None, str(text).replace(" ", ",").split(",")):
        a, _, b = tok.partition(":")
        if not b or int(b) >= int(a):
            sys.exit(f"Error: --stop-low expects stage:state with state < stage, got {tok}")
        STOP_LOW[int(a)] = int(b)


def check_template(args):
    for t in (args.prod_template, args.prod_template_eq):
        if not t:
            continue
        tmpl = Path(t).read_text()
        for key in ("{crdfile_list}", "{update_conf}", "{nstlim}"):
            if key not in tmpl:
                sys.exit(f"Error: {t} has no {key}")


def write_sources(segdir, job):
    with open(segdir / "sources.txt", "w") as f:
        for kind, src in job:
            if kind == "eq":
                f.write(f"eq {src[0]} {src[1]}\n" if isinstance(src, tuple) else f"eqrst {src}\n")
            else:
                f.write(f"entry {src}\n")


def read_sources(fname):
    job = []
    for line in Path(fname).read_text().splitlines():
        c = line.split()
        if not c:
            continue
        if c[0] == "eq":
            job.append(("eq", (c[1], int(c[2]))))
        elif c[0] == "eqrst":
            job.append(("eq", c[1]))
        else:
            job.append(("entry", c[1]))
    return job


def run_job(args, j, states, segdir, job):
    """Run the starting points `job` (list of (kind, source)) of stage j in one
    pmemd job (crdfile_list) in segdir; extract the entry points into j+1."""
    kind = job[0][0]
    r0, r1 = stop_bounds(states, j)
    segdir.mkdir(parents=True, exist_ok=True)
    if not (segdir / "sources.txt").exists():
        write_sources(segdir, job)
    # entry points left by an interrupted earlier run of this job
    for f in entry_dir(args.workdir, j + 1).glob(f"{segdir.parent.name}_{segdir.name}_f*"):
        f.unlink()
    prm = segdir / "system.prmtop"
    if not prm.exists():
        prm.symlink_to(args.prmtop)

    if kind == "eq":
        # restarts of the equilibrium frames (velocities are kept if the
        # equilibrium trajectory has them; otherwise new MB velocities)
        srcs = []
        for n, (_, src) in enumerate(job, start=1):
            if isinstance(src, tuple):                   # (nc, frame)
                rst = (segdir / f"start{n:04d}.rst7").resolve()
                make_restart(args.cpptraj, segdir / "system.prmtop", src[0], src[1], rst, segdir)
            else:                                        # restart file
                rst = Path(src).resolve()
            srcs.append(rst)
        has_vel = check_restart(srcs[0], need_velocity=False)
        irest, ntx = (1, 5) if has_vel else (0, 1)
        nstlim = args.nstlim_eq
    else:
        srcs = [Path(p).resolve() for _, p in job]
        irest, ntx = 1, 5
        nstlim = args.nstlim_entry
    (segdir / "starts.list").write_text("\n".join(map(str, srcs)) + "\n")
    shutil.copy2(srcs[0], segdir / "input.rst7")
    term, ntrans = "COUNT", len(srcs)
    update_conf, flist = ".true.", (segdir / "starts.list").resolve()

    # output of an interrupted earlier run of this job (transcount appends to cv.dat)
    for name in ("cv.dat", "cv.dat.tmp", "prod.nc", "prod.rst7", "mdinfo"):
        (segdir / name).unlink(missing_ok=True)
    tmpl = args.prod_template_eq if (kind == "eq" and args.prod_template_eq) else args.prod_template
    lo, up = states[j - 1]
    write_input(tmpl, segdir / "prod.in", segdir / "cv.dat",
                r0, r1, irest, ntx, args.ig, term, ntrans, update_conf, flist, nstlim, lo, up)
    # pmemd is run in the directory where this script was started, so that
    # relative paths in the template (e.g. ../molinfo/...) keep their meaning
    sd = segdir.resolve()
    run_command(f"{args.pmemd} -O -i {sd}/prod.in -p {sd}/system.prmtop "
                f"-c {sd}/input.rst7 -r {sd}/prod.rst7 -x {sd}/prod.nc "
                f"-o {sd}/prod.out -inf {sd}/mdinfo")

    # Sub-segment k (#SPLIT) started from the k-th structure of the list.
    # For entry starts, the entry history (record before the entry ... start
    # frame) is put in front, so that IEPDYN sees the start as an entry into
    # j from j-1 and measures the residence time from the actual entry; the
    # start frame itself is recorded here because the MD writes no record at
    # step 0.
    raw = read_cv_segments(segdir / "cv.dat")
    nsub, note = min(len(raw), len(srcs)), ""
    if len(raw) < len(srcs):
        opt = "--nstlim-eq" if kind == "eq" else "--nstlim-entry"
        note = f"only {len(raw)} of {len(srcs)} starts were run (increase {opt})"
        print(f"Warning: {note}", flush=True)
    prefixes = [read_hist(p) for p in srcs[:nsub]] if kind == "entry" else None
    write_cv(segdir / "cv_used.dat",
             [(prefixes[k] if prefixes else []) + raw[k] for k in range(nsub)])

    nent = 0
    # entry points (or interior candidates) are needed only for a state j+1
    # that is not started from equilibrium structures
    if j + 1 < len(states) and (j + 1) not in parse_ids(getattr(args, "eq_states", "") or ""):
        nent = extract_entries(args, j, segdir, states, segdir / "prod.nc",
                               nsub=nsub, prefixes=prefixes, skip=equil_frames(segdir / "prod.in"))
    if args.delete_nc:
        (segdir / "prod.nc").unlink(missing_ok=True)
    elif args.stride_nc > 1 and (segdir / "prod.nc").exists():
        thin_trajectory(args.cpptraj, segdir / "system.prmtop", segdir / "prod.nc",
                        args.stride_nc, segdir)
    out = segment_outcomes(segdir / "cv_used.dat", j, states)
    (segdir / "DONE").write_text(
        f"{kind} {len(job)} starts, {nsub} run\n" + "".join(f"  {s}\n" for _, s in job) +
        f"entries_into_{j + 1} {nent}\n"
        f"outcomes plus {out[0]} minus {out[1]} censored {out[2]}\n"
        f"stride_nc {1 if args.delete_nc else args.stride_nc}\n" + (f"note {note}\n" if note else ""))
    print(f"state {j} {segdir.name}: {nsub} segments (+{out[0]} -{out[1]} "
          f"censored {out[2]}), {nent} entries into {j + 1}", flush=True)
    return nsub


def cmd_run(args):
    states = read_states(args.states)
    j = args.stage
    if not 1 <= j < len(states):
        sys.exit(f"Error: stage must be in 1..{len(states) - 1}")
    eq_states = parse_ids(args.eq_states)
    rng = random.Random(args.seed + 1000 * j)
    check_template(args)

    sdir = stage_dir(args.workdir, j)
    sdir.mkdir(parents=True, exist_ok=True)
    plan = sdir / "plan.txt"
    if plan.exists():
        pick = read_sources(plan)
    else:
        pick = starting_points(args, j, eq_states, rng)
        write_sources(sdir, pick)
        (sdir / "sources.txt").replace(plan)

    # jobs: --batch-eq (equilibrium starts) or --batch (entry starts) starting
    #       points per job, run one after another by transcount (crdfile_list)
    kind = pick[0][0]
    size = args.batch_eq if kind == "eq" else args.batch
    jobs = [pick[i:i + size] for i in range(0, len(pick), size)]

    if args.plan_only:
        print(f"Wrote {plan} ({len(pick)} starting points, {len(jobs)} jobs)")
        return
    i0, i1 = args.seg_range if args.seg_range else (1, len(jobs))
    for ijob in range(i0, min(i1, len(jobs)) + 1):
        segdir = sdir / f"seg{ijob:05d}"
        if (segdir / "DONE").exists():
            continue
        run_job(args, j, states, segdir, jobs[ijob - 1])


# ==========================================================
# auto (adaptive number of segments)
# ==========================================================

def segment_outcomes(cvfile, j, states):
    """(plus, minus, censored) of the sub-segments of a stage-j job.
    plus  : ended at/above r1 (entered j+2); if j+1 is the last state (no j+2),
            entered j+1
    minus : ended below r0 (entered j-2)
    censored: neither (nstlim reached)"""
    r0, r1 = stop_bounds(states, j)
    last = j + 1 >= len(states)
    lo_last = states[-1][0]
    npl = nmi = ncen = 0
    for seg in read_cv_segments(cvfile):
        x = seg[-1][1]
        if x >= r1 or (last and any(v >= lo_last for _, v in seg)):
            npl += 1
        elif x < r0:
            nmi += 1
        else:
            ncen += 1
    return npl, nmi, ncen


def segment_exits(cvfile, j, states):
    """(up, down, none): direction of the first exit from state j of each
    sub-segment (from the visit of j it starts with; for entry starts, the
    visit that begins with the entry).  up = into j+1, down = into j-1."""
    nup = ndn = nno = 0
    for seg in read_cv_segments(cvfile):
        s = [state_of(x, states) for _, x in seg]
        try:
            n0 = s.index(j)
        except ValueError:
            nno += 1
            continue
        out = next((v for v in s[n0:] if v != j), None)
        if out is None:
            nno += 1
        elif out > j or out == 0 and seg[-1][1] >= states[-1][1]:
            nup += 1
        else:
            ndn += 1
    return nup, ndn, nno


def segment_visits(cvfile, j, states):
    """(up, down, n): number of sub-segments in which state j was left at least
    once into j+1 (up) / j-1 (down), and the number of sub-segments.  All
    visits of j count (also re-entries), as all of them are used by IEPDYN;
    a sub-segment is counted once per direction, however often it recrosses."""
    nup = ndn = n = 0
    for seg in read_cv_segments(cvfile):
        n += 1
        s = [state_of(x, states) for _, x in seg]
        up = dn = False
        for a, (b, (_, x)) in zip(s, zip(s[1:], seg[1:])):
            if a != j or b == j:
                continue
            if b > j or (b == 0 and x >= states[-1][1]):
                up = True
            else:
                dn = True
        nup += up
        ndn += dn
    return nup, ndn, n


STALE_MIN = 10.0     # a WORKING lock without heartbeat for this long is taken over (--stale)
HEARTBEAT = 60.0     # seconds between heartbeats of a running job


class Lock:
    """Lock directory (mkdir is atomic, also on NFS) with a heartbeat file.

    <job dir>/WORKING : the job is being run by some process (host, pid and
                        SLURM job id in WORKING/info); removed when the job is
                        finished (then DONE exists)
    <stage dir>/LOCK  : short lock while a process chooses the starting points
                        of a new job
    A lock whose heartbeat is older than --stale minutes (crashed process) is
    taken over."""

    def __init__(self, path):
        self.d = Path(path)
        self._stop = None

    def now(self):
        """Current time of the file system of the lock (on NFS the time
        stamps are set by the server, whose clock may differ from that of
        this node): mtime of a probe file touched now, next to the lock."""
        probe = self.d.parent / f".clock.{socket.gethostname()}.{os.getpid()}"
        try:
            probe.touch()
            os.utime(probe, None)
            t = probe.stat().st_mtime
            probe.unlink(missing_ok=True)
            return t
        except OSError:
            return time.time()

    def heartbeat_age(self):
        now = self.now()
        for p in (self.d / "heartbeat", self.d):
            try:
                return now - p.stat().st_mtime
            except FileNotFoundError:
                continue
        return None

    def alive(self):
        age = self.heartbeat_age()
        return age is not None and age < STALE_MIN * 60

    def acquire(self):
        try:
            self.d.mkdir()
        except FileExistsError:
            if self.alive():
                return False
            # Take-over under a second lock, so that two processes that both
            # found the lock stale cannot both take it over (the second one
            # would otherwise remove the new lock of the first one).
            tk = self.d.with_name(self.d.name + ".takeover")
            try:
                tk.mkdir()
            except FileExistsError:
                try:                                     # left by a crashed process
                    if self.now() - tk.stat().st_mtime > 120:
                        shutil.rmtree(tk, ignore_errors=True)
                except FileNotFoundError:
                    pass
                return False
            try:
                if self.alive():                         # taken over meanwhile
                    return False
                print(f"Note: stale lock {self.d} taken over", flush=True)
                shutil.rmtree(self.d, ignore_errors=True)
                try:
                    self.d.mkdir()
                except FileExistsError:
                    return False
            finally:
                shutil.rmtree(tk, ignore_errors=True)
        (self.d / "info").write_text(
            f"host {socket.gethostname()} pid {os.getpid()} "
            f"slurm_job {os.environ.get('SLURM_JOB_ID', '-')} start {time.ctime()}\n")
        (self.d / "heartbeat").touch()
        self._stop = threading.Event()

        def beat():
            while not self._stop.wait(HEARTBEAT):
                try:
                    os.utime(self.d / "heartbeat", None)   # server time on NFS
                except Exception:
                    pass
        threading.Thread(target=beat, daemon=True).start()
        return True

    def wait_acquire(self, poll=2.0):
        while not self.acquire():
            time.sleep(poll)

    def release(self):
        if self._stop is not None:
            self._stop.set()
        shutil.rmtree(self.d, ignore_errors=True)


def run_job_locked(args, j, states, segdir, job, lock=None):
    """run_job under the WORKING lock of segdir (acquired here unless given)."""
    if lock is None:
        lock = Lock(segdir / "WORKING")
        if not lock.acquire():
            return None                      # someone else is running it
    try:
        return run_job(args, j, states, segdir, job)
    finally:
        lock.release()


class Stages:
    """Bookkeeping of all stages in workdir (for 'auto' and 'status')."""

    def __init__(self, args):
        self.args = args
        self.states = read_states(args.states)
        self.eq_states = parse_ids(args.eq_states)
        self.nstage = len(self.states) - 1

    def segdirs(self, j):
        return sorted(stage_dir(self.args.workdir, j).glob("seg[0-9]*"))

    def status(self, j):
        st = dict(N=0, plus=0, minus=0, cens=0, up=0, down=0, vup=0, vdown=0,
                  used=Counter(), pending=[], running=[], njob=0)
        for sd in self.segdirs(j):
            st["njob"] += 1
            src = sd / "sources.txt"
            if (sd / "DONE").exists():
                c = self.job_counts(sd, j)
                for k in ("N", "plus", "minus", "cens", "up", "down", "vup", "vdown"):
                    st[k] += c[k]
            elif Lock(sd / "WORKING").alive():
                st["running"].append(sd)
            elif src.exists():
                st["pending"].append(sd)
            if src.exists():
                st["used"].update(self.key(k, s) for k, s in read_sources(src))
        return st

    def job_counts(self, sd, j):
        """Counts of a finished job (cached in <job>/counts.json for the
        current stop boundaries)."""
        r0, r1 = stop_bounds(self.states, j)
        tag = f"{r0}:{r1}"
        cache = sd / "counts.json"
        try:
            c = json.loads(cache.read_text())
            if c.get("tag") == tag:
                return c
        except Exception:
            pass
        cvf = sd / "cv_used.dat"
        if not cvf.exists():
            cvf = sd / "cv.dat"
        p, m, cc = segment_outcomes(cvf, j, self.states)
        u, d, _ = segment_exits(cvf, j, self.states)
        vu, vd, _ = segment_visits(cvf, j, self.states)
        c = dict(tag=tag, N=p + m + cc, plus=p, minus=m, cens=cc, up=u, down=d, vup=vu, vdown=vd)
        try:
            tmp = sd / "counts.json.tmp"
            tmp.write_text(json.dumps(c))
            tmp.replace(cache)
        except Exception:
            pass
        return c

    @staticmethod
    def key(kind, src):
        return f"{src[0]}:{src[1]}" if isinstance(src, tuple) else str(Path(src).resolve())

    def candidates(self, j):
        if j in self.eq_states:
            return eq_candidates(self.args.eqlist, j)
        return [("entry", str(p.resolve())) for p in sorted(entry_dir(self.args.workdir, j).glob("*.rst7"))]

    def free(self, j, level=1):
        """Candidates, and those used fewer than `level` times (least used first)."""
        used = self.status(j)["used"]
        cand = self.candidates(j)
        fr = [c for c in cand if used[self.key(*c)] < level]
        fr.sort(key=lambda c: used[self.key(*c)])
        return cand, fr

    def counts(self, st):
        """(forward, backward) counts used by the criterion (--count)."""
        if self.args.count == "visit":
            return st["vup"], st["vdown"]
        if self.args.count == "exit":
            return st["up"], st["down"]
        return st["plus"], st["minus"]

    def done(self, j):
        a, st = self.args, self.status(j)
        fw, bw = self.counts(st)
        ok = fw >= a.nmin
        jb = 3 if a.count == "end" else 2         # backward side exists from this state on
        back = j >= jb or (a.count == "end" and j in STOP_LOW)   # --stop-low: ends in that state
        if a.require == "both" and back:
            ok = ok and bw >= a.nmin
        n0 = a.n0_eq if (j in self.eq_states and a.n0_eq is not None) else a.n0
        return (ok and st["N"] >= n0) or st["N"] >= a.nmax

    def size(self, j):
        return self.args.batch_eq if j in self.eq_states else self.args.batch

    def new_job(self, j, depth=0):
        """Run one more job of stage j.  Entry points: unused ones first, then
        (--max-reuse > 1) the least used ones, at most --max-reuse times each;
        if that is not enough, more jobs of stage j-1 are run first (recursively)."""
        a = self.args
        n = self.size(j)
        R = 1 if j in self.eq_states else max(1, a.max_reuse)
        if j not in self.eq_states:
            while len(self.free(j, R)[1]) < n and j - 1 >= 1 and \
                    self.status(j - 1)["N"] < a.nmax:
                print(f"Stock of entry points into state {j}: {len(self.free(j, R)[1])} "
                      f"usable < {n}; one more job of state {j - 1}", flush=True)
                if self.new_job(j - 1, depth + 1) == 0:
                    break
        # choose the starting points and create the job directory under the
        # stage lock, so that several processes never take the same points
        sdir = stage_dir(a.workdir, j)
        sdir.mkdir(parents=True, exist_ok=True)
        slock = Lock(sdir / "LOCK")
        slock.wait_acquire()
        try:
            segdir, job = self._choose(j, n, R)
            segdir.mkdir()
            write_sources(segdir, job)
            wlock = Lock(segdir / "WORKING")
            wlock.acquire()
        finally:
            slock.release()
        nsub = run_job_locked(a, j, self.states, segdir, job, lock=wlock)
        self.write_progress()
        return nsub

    def _choose(self, j, n, R):
        a = self.args
        cand, fresh = self.free(j, 1)
        if not cand:
            sys.exit(f"Error: no starting points for state {j}")
        idx = [int(p.name[3:]) for p in self.segdirs(j)]
        njob = max(idx, default=0) + 1
        rng = random.Random(a.seed + 1000 * j + 17 * njob)
        if len(fresh) >= n:
            job = rng.sample(fresh, n)
        else:
            job = list(fresh)
            if R > 1:
                # same coordinates and velocities, new random numbers of the
                # thermostat; every point gets the same number of segments up to
                # the last round, whose points are chosen at random
                used = self.status(j)["used"]
                for lev in range(1, R):
                    if len(job) >= n:
                        break
                    more = [c for c in cand if used[self.key(*c)] == lev]
                    rng.shuffle(more)
                    job += more[:n - len(job)]
                if len(job) > len(fresh):
                    print(f"Note: entry points into state {j} are used again "
                          f"(at most {R} times each)", flush=True)
            if len(job) < n:
                if j in self.eq_states or not job:
                    print(f"Warning: only {len(job)} usable starting points for state {j}; "
                          f"points are reused", flush=True)
                    job += [rng.choice(cand) for _ in range(n - len(job))]
                else:
                    print(f"Note: only {len(job)} usable entry points into state {j} "
                          f"(state {j - 1} reached --nmax); smaller job", flush=True)
        return stage_dir(a.workdir, j) / f"seg{njob:05d}", job

    def table(self):
        lines = ["# state  kind   jobs     N  seg_up seg_down  first_up first_down  plus(j+2)"
                 " minus(j-2) censored  points_used/points  uses  done"]
        for j in range(1, self.nstage + 1):
            if not stage_dir(self.args.workdir, j).exists() and \
                    not entry_dir(self.args.workdir, j).exists():
                continue
            st = self.status(j)
            cand = self.candidates(j) if (j in self.eq_states and self.args.eqlist) or \
                j not in self.eq_states else []
            kind = "eq" if j in self.eq_states else "entry"
            lines.append(f"{j:6d}  {kind:5s} {st['njob']:5d} {st['N']:5d} {st['vup']:7d} "
                         f"{st['vdown']:8d} {st['up']:9d} {st['down']:10d} "
                         f"{st['plus']:10d} {st['minus']:10d} {st['cens']:8d}"
                         f"  {len(st['used']):9d}/{len(cand):<8d} {sum(st['used'].values()):5d}"
                         f"  {'yes' if self.done(j) else 'no'}")
        return "\n".join(lines) + "\n"

    def write_progress(self):
        p = Path(self.args.workdir) / "progress.txt"
        tmp = p.with_name(f"progress.txt.{os.getpid()}")
        try:
            tmp.write_text(self.table())
            tmp.replace(p)
        except Exception as e:
            print(f"Warning: progress.txt not written ({e})", flush=True)


def cmd_auto(args):
    """Several processes (e.g. identical SLURM jobs) can run this on the same
    workdir at the same time: every job directory is run by one process only
    (WORKING lock), and the starting points of a new job are chosen under a
    stage lock.  Stage j is started only when no job of stage j-1 is running,
    so that it uses the complete stock of stage j-1."""
    global STALE_MIN
    STALE_MIN = getattr(args, "stale", STALE_MIN)
    S = Stages(args)
    check_template(args)
    stages = sorted(parse_ids(args.stages))
    if not stages or stages[0] < 1 or stages[-1] > S.nstage:
        sys.exit(f"Error: --stages must be in 1..{S.nstage}")

    def resume(j):
        """unfinished jobs nobody is running (e.g. after an interruption) are
        run again with the same starting points"""
        for sd in S.status(j)["pending"]:
            lock = Lock(sd / "WORKING")
            if lock.acquire():
                if (sd / "DONE").exists():          # finished meanwhile
                    lock.release()
                    continue
                print(f"Resuming {sd}", flush=True)
                run_job_locked(args, j, S.states, sd, read_sources(sd / "sources.txt"), lock=lock)

    for j in range(1, S.nstage + 1):
        resume(j)
    for j in stages:
        waited = False
        while True:
            # wait for the jobs of stage j-1 that other processes are running
            # (not for equilibrium-start stages: they do not use stage j-1)
            if j not in S.eq_states and j - 1 >= 1 and S.status(j - 1)["running"]:
                if not waited:
                    print(f"Waiting for running jobs of state {j - 1}", flush=True)
                    waited = True
                time.sleep(30)
                continue
            resume(j)
            if S.done(j):
                break
            if S.new_job(j) == 0:
                print(f"Warning: a job of state {j} ran no segment; stop", flush=True)
                break
        S.write_progress()
        st = S.status(j)
        msg = "" if st["N"] < args.nmax else " (reached --nmax)"
        run = f", {len(st['running'])} jobs still running elsewhere" if st["running"] else ""
        print(f"state {j} done{msg}: N {st['N']}, seg_up {st['vup']}, seg_down {st['vdown']}, "
              f"first_up {st['up']}, first_down {st['down']}, "
              f"plus {st['plus']}, minus {st['minus']}, "
              f"censored {st['cens']}{run}", flush=True)
    print(S.table(), end="")


def cmd_status(args):
    S = Stages(args)
    print(S.table(), end="")


# ==========================================================
# collect
# ==========================================================

def core_assign(segs, states, delta):
    """CV series with core-based (hysteresis) state assignment.

    The core of state b is [lo_b + delta, up_b - delta) (no margin at the
    outer bounds of the first and the last state).  A sub-segment keeps the
    state it is assigned to (that of its first record) until the CV enters
    the core of another state; meanwhile the CV is replaced by the nearest
    value inside the assigned state, so that IEPDYN sees no state change.
    Recrossings of a boundary that do not reach the next core are thus not
    transitions."""
    n = len(states)
    core = []
    for b, (lo, up) in enumerate(states, start=1):
        clo = lo + (delta if b > 1 else 0.0)
        cup = up - (delta if b < n else 0.0)
        if cup <= clo:
            sys.exit(f"Error: --core {delta}: state {b} ({lo} - {up}) has no core")
        core.append((clo, cup))
    out = []
    for seg in segs:
        new, a = [], None
        for t, x in seg:
            if a is None:
                a = state_of(x, states)
            else:
                for b, (clo, cup) in enumerate(core, start=1):
                    if b != a and clo <= x < cup:
                        a = b
                        break
            if a == 0:
                new.append((t, x))
                continue
            lo, up = states[a - 1]
            if x >= up:
                x = up - 1e-7 * max(1.0, abs(up))
            elif x < lo:
                x = lo
            new.append((t, x))
        out.append(new)
    return out


def cmd_collect(args):
    """flist (CV files) and f_unperturbed_id (state, use_for_Rij) for IEPDYN.
    use_for_Rij = 1 for equilibrium starts, 0 for entry starts.
    With --core DELTA, core-assigned CV files (cv_core<DELTA>.dat, see
    core_assign) are written next to the CV files and listed instead."""
    eq_states = parse_ids(args.eq_states)
    states = read_states(args.states) if args.core > 0 else None
    if args.core > 0 and not args.states:
        sys.exit("Error: --core needs --states")
    fl, fu = [], []
    nskip = {}
    for sdir in sorted(Path(args.workdir).glob("state[0-9][0-9][0-9][0-9]")):
        j = int(sdir.name[5:])
        for segdir in sorted(sdir.glob("seg[0-9]*")):
            if not (segdir / "DONE").exists():
                continue
            cvf = segdir / "cv_used.dat"
            if not cvf.exists():
                cvf = segdir / "cv.dat"
            if args.core > 0:
                cf = segdir / f"cv_core{args.core:g}.dat"
                if not cf.exists() or cf.stat().st_mtime < cvf.stat().st_mtime:
                    tmp = cf.with_name(cf.name + f".{os.getpid()}")
                    write_cv(tmp, core_assign(read_cv_segments(cvf), states, args.core))
                    tmp.replace(cf)
                cvf = cf
                # a job without any state change (all its segments stayed in the
                # state they started in, e.g. stopped by a plain boundary before
                # the next core) has no visit and no first exit: IEPDYN stops
                # with "No reaction is observed" for such a file
                moved = any(len({state_of(x, states) for _, x in sg}) > 1
                            for sg in read_cv_segments(cvf))
                if not moved:
                    nskip[j] = nskip.get(j, 0) + 1
                    continue
            fl.append(str(cvf.resolve()))
            fu.append(f"{j} {1 if j in eq_states else 0}")
    Path(args.prefix + ".flist").write_text("\n".join(fl) + "\n")
    Path(args.prefix + ".funp").write_text("\n".join(fu) + "\n")
    print(f"Wrote {len(fl)} segments to {args.prefix}.flist / {args.prefix}.funp")
    for j in sorted(nskip):
        print(f"Note: --core {args.core:g}: {nskip[j]} jobs of state {j} left out "
              f"(no state change after the core assignment)")


# ==========================================================
# Main
# ==========================================================

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    q = sub.add_parser("eqlist", help="frames of equilibrium runs in each state")
    q.add_argument("--states", required=True)
    q.add_argument("--eqruns", required=True, help="lines: state nc cvfile")
    q.add_argument("--cv-offset", type=int, default=0,
                   help="# of CV records before the one of trajectory frame 1 (e.g. 1 if the "
                        "CV file has a record at step 0)")
    q.add_argument("--out", required=True)

    def add_common(q, md=True):
        q.add_argument("--eq-states", required=True, help="states started from equilibrium (e.g. 1-3)")
        q.add_argument("--states", required=True)
        q.add_argument("--eqlist", default=None, help="output of eqlist (needed for eq-states)")
        q.add_argument("--workdir", default="run")
        q.add_argument("--batch", type=int, default=50,
                       help="# of entry points run in one pmemd job (crdfile_list)")
        q.add_argument("--batch-eq", type=int, default=10,
                       help="# of equilibrium frames run in one pmemd job (crdfile_list)")
        q.add_argument("--rmax", type=float, default=None,
                       help="upper limit of the upper stop boundary r1 (e.g. 40 for the "
                            "last states)")
        q.add_argument("--stop-low", default="",
                       help="stage:state pairs; the segments of the stage end when they "
                            "enter that (lower) state instead of j-2, e.g. 2:1 (state 2 has "
                            "no state j-2, so its segments would wander in the well)")
        q.add_argument("--stop-core", type=float, default=0.0,
                       help="move the stop boundaries by this (CV units) into the cores of the "
                            "states where the segments end (for collect --core with the same value)")
        if not md:
            return
        q.add_argument("--prod-template", required=True)
        q.add_argument("--prod-template-eq", default=None,
                       help="template for the equilibrium starts (default: --prod-template), "
                            "e.g. with a restrained equilibration (nmropt, equil_nstep)")
        q.add_argument("--prmtop", required=True)
        q.add_argument("--pmemd", default="pmemd.cuda")
        q.add_argument("--cpptraj", default="cpptraj")
        q.add_argument("--stride-nc", type=int, default=1,
                       help="keep frames N, 2N, 3N, ... of prod.nc after the entry points are "
                            "extracted (N in frames; 1 = keep all)")
        q.add_argument("--cv-offset", type=int, default=0,
                       help="# of CV records before the one of trajectory frame 1")
        q.add_argument("--ig", default="-1")
        q.add_argument("--nstlim-eq", default="5000000",
                       help="{nstlim} for equilibrium starts (upper limit of the whole job)")
        q.add_argument("--nstlim-entry", default="5000000",
                       help="{nstlim} for entry starts (upper limit of the whole job)")
        q.add_argument("--seed", type=int, default=12345, help="seed for choosing starting points")
        q.add_argument("--delete-nc", action="store_true",
                       help="delete prod.nc after the entry points are extracted")

    def add_adaptive(q):
        q.add_argument("--nmin", type=int, default=10,
                       help="required # of forward and backward events (see --count)")
        q.add_argument("--count", choices=("visit", "exit", "end"), default="visit",
                       help="visit: segments that left j (any visit) into j+1 / j-1 at least once; "
                            "exit: first exit from j into j+1 (up) / j-1 (down) of each segment; "
                            "end: segment ended in j+2 (plus) / j-2 (minus)")
        q.add_argument("--require", choices=("both", "plus"), default="both",
                       help="both: forward and backward >= nmin (backward only where it "
                            "exists); plus: forward >= nmin")
        q.add_argument("--max-reuse", type=int, default=1,
                       help="an entry point may start up to this many segments (1: no reuse); "
                            "used before more jobs of the previous stage are run")
        q.add_argument("--n0", type=int, default=50,
                       help="minimum # of segments per state (in addition to --nmin); "
                            "stages with few segments give noisy (and biased) kernels")
        q.add_argument("--n0-eq", type=int, default=None,
                       help="--n0 for the equilibrium states (default: --n0)")
        q.add_argument("--nmax", type=int, default=1000,
                       help="maximum # of segments per state")
        q.add_argument("--stale", type=float, default=10.0,
                       help="minutes without heartbeat after which a WORKING / LOCK lock "
                            "(crashed process) is taken over")

    q = sub.add_parser("run", help="run segments of one stage")
    q.add_argument("--stage", type=int, required=True)
    q.add_argument("--nseg", type=int, required=True, help="# of segments of the stage")
    add_common(q)
    q.add_argument("--plan-only", action="store_true",
                   help="only choose the starting points (plan.txt); run this once before "
                        "splitting a stage over several jobs with --seg-range")
    q.add_argument("--seg-range", type=int, nargs=2, default=None, metavar=("FIRST", "LAST"),
                   help="run only these segments (to split a stage over several jobs)")

    q = sub.add_parser("auto", help="run stages with an adaptive number of segments")
    q.add_argument("--stages", required=True, help="stages to run, in increasing order (e.g. 1-11)")
    add_common(q)
    add_adaptive(q)

    q = sub.add_parser("status", help="segment counts of all stages")
    add_common(q, md=False)
    add_adaptive(q)

    q = sub.add_parser("collect", help="file list and f_unperturbed_id for IEPDYN")
    q.add_argument("--workdir", default="run")
    q.add_argument("--eq-states", required=True)
    q.add_argument("--prefix", default="iepdyn")
    q.add_argument("--states", default=None, help="statedef.dat (needed with --core)")
    q.add_argument("--core", type=float, default=0.0,
                   help="core margin (CV units): a transition is counted only when the CV enters "
                        "the core [lo + core, up - core) of another state (0: plain states)")

    args = p.parse_args()
    global RMAX
    RMAX = getattr(args, "rmax", None)
    global STOP_CORE
    STOP_CORE = getattr(args, "stop_core", 0.0) or 0.0
    set_stop_low(getattr(args, "stop_low", ""))
    for key in ("states", "eqruns", "eqlist", "prod_template", "prod_template_eq", "prmtop",
                "workdir"):
        if getattr(args, key, None):
            setattr(args, key, str(Path(getattr(args, key)).expanduser().resolve()))

    {"eqlist": cmd_eqlist, "run": cmd_run, "auto": cmd_auto, "status": cmd_status,
     "collect": cmd_collect}[args.cmd](args)


if __name__ == "__main__":
    main()
