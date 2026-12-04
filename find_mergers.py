import numpy as np
import symlib
import scipy.spatial as spatial
# Begin AI imports.
import argparse
import os.path as path
import sys

import h5py
# End AI imports.

def main():
    args, ok = parse_command_line()
    if not ok:
        print_error()
        exit(1)
        
    for i, sim_dir in enumerate(get_sim_dirs(args)):
        args["current_index"] = (
            i if args["host_index"] == -1 else args["host_index"])
        is_host_merger = analyse_host_mergers(sim_dir)
        
        is_sub_merger, corrected_ok, apo_ok = analyse_sub_mergers(sim_dir)
        is_merger = is_host_merger | is_sub_merger

        write_output(args, is_merger, corrected_ok, apo_ok)

def analyse_host_mergers(sim_dir):
    """ analyse_host_mergers checks the raw print_core_catalogue.py output
    in the snapshot after the last "ok" snapshot of each Symfind subhalo.

    analyse_host_mergers returns an n_halo-length boolean array, is_merged. To
    be merged, a halo must (1) not exist in the final snapshot (2) exist for
    at least one snapshot (3) in the first snapshot after the last "ok"
    snapshot, its raw r50 must be strictly greater than the distance of its
    raw centre from the host centre, matching the Symfind-1 rejection cut.
    Overlap counts as a merger even if other rejection criteria also fail;
    those criteria do not need to be checked. The main host is never merged.

    Raw positions are host-relative physical kpc, as is r50. Existing raw
    rows contain the measurements needed; particle rereads are unnecessary.
    If the required raw row is missing, leave is_merged False.

    All returned arrays use the halo ordering of read_symfind and
    read_rockstar with default arguments, including the main host at index 0.
    Raw text indices instead refer to read_subhalos with
    include_false_selections=True. Read that unfiltered history and define
    keep = ~hist["false_selection"]. Construct a raw-to-default index map
    filled with -1, then set map[keep] = np.arange(np.sum(keep)). Ignore raw
    rows mapped to -1; use the mapped index for all other rows. Filtering
    preserves the original order; no mass sorting is needed.

    Use the default read_symfind run selection: fid4 if available, otherwise
    fid3. Read the corresponding core_<suffix>.<number>.txt files in numeric
    file order. If multiple rows describe the same halo and snapshot, the
    later file wins, matching convert_core_catalogue.py.
    """
    # - Code should use as much verbatim Symfind-1 code as is reasonable.
    #   Verbatim Symfind-1 code does not need AI flags.
    # Begin AI implementation plan.
    # - Read the default Symfind catalogue and initialize is_merged False.
    # - For each non-host halo with any ok snapshots and no final-snapshot
    #   detection, record the snapshot immediately after its last ok.
    # - Read unfiltered subhalo histories and build the raw-to-default map
    #   from the false_selection mask, leaving excluded indices at -1.
    # - Select fid4 if cores_fid4.dat exists, otherwise fid3, matching symlib.
    # - Read matching numbered raw text files in numeric order, reusing the
    #   converter's file-discovery and column-reading code where practical.
    # - For rows matching a target halo and snapshot, assign the result of
    #   r50 > sqrt(sum(x**2)); later files overwrite earlier results, even
    #   when the later result is False. Leave missing targets False.
    # - Return the boolean array in default-reader order with host False.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    sf, _ = symlib.read_symfind(sim_dir)
    is_merged = np.zeros(len(sf), dtype=bool)
    target_snap = np.full(len(sf), -1, dtype=int)
    for i in range(1, len(sf)):
        snaps = np.flatnonzero(sf["ok"][i])
        if len(snaps) > 0 and not sf["ok"][i,-1]:
            target_snap[i] = snaps[-1] + 1
    if not np.any(target_snap >= 0):
        return is_merged

    _, hist = symlib.read_subhalos(
        sim_dir, include_false_selections=True)
    keep = ~hist["false_selection"]
    raw_to_default = np.full(len(hist), -1, dtype=int)
    raw_to_default[keep] = np.arange(np.sum(keep))

    halo_dir = path.join(sim_dir, "halos")
    suffix = "fid4" if path.isfile(
        path.join(halo_dir, "cores_fid4.dat")) else "fid3"
    file_fmt = path.join(halo_dir, "core_%s.%%d.txt" % suffix)

    # Match the converter's contiguous numbered-file discovery. Stream rows
    # so raw measurements for unrelated snapshots need not be kept in memory.
    i_file = 0
    while path.exists(file_fmt % i_file):
        with open(file_fmt % i_file) as fp:
            for line in fp:
                cols = line.split("#", 1)[0].split()
                if not cols:
                    continue
                snap, raw_index = int(cols[0]), int(cols[1])
                if not 0 <= raw_index < len(raw_to_default):
                    raise ValueError("Raw halo index out of range: %d" %
                                     raw_index)
                i = raw_to_default[raw_index]
                if i < 0 or target_snap[i] < 0 or snap != target_snap[i]:
                    continue
                x = np.array(cols[2:5], dtype=float)
                r50 = float(cols[9])
                is_merged[i] = r50 > np.sqrt(np.sum(x**2))
        i_file += 1

    return is_merged
    # End AI implementation.

def analyse_sub_mergers(sim_dir):
    """ analyse_sub_mergers is a driver around flag_major_mergers

    Every parent returned by find_parents is passed to flag_major_mergers.
    Use the Symfind catalogue's original ok flags for hosts_ok, masked to
    False before the child's accretion snapshot onto each parent returned by
    find_parents. Do not use corrected_ok or apo_ok for parent validity.
    Use Symfind positions for subhaloes and the origin for the main host.
    Parent positions before the parent is valid do not contribute.

    Return (is_merged, corrected_ok, apo_ok). For each subhalo, corrected_ok
    is the helper's is_intact and apo_ok is is_far & is_intact. is_merged has
    shape (n_halo,); both masks have shape (n_halo, n_snap). All arrays are
    boolean and use the default read_symfind/read_rockstar halo ordering.
    The main host has corrected_ok and apo_ok all True and is_merged False.
    Its parent-validity mask is all True, subject to the child's accretion
    snapshot mask above.
    """
    # Begin AI implementation plan.
    # - Read the default Symfind catalogue and call find_parents(sim_dir).
    # - Allocate boolean merger flags and two masks with catalogue dimensions.
    # - Set both main-host masks True and its merger flag False.
    # - For each other halo, build distance and validity arrays for every
    #   returned parent. Use the origin for the host and Symfind positions
    #   for other parents, whose validity is their original Symfind ok.
    # - Mask parent validity False before the corresponding accretion snap;
    #   never modify the catalogue's original ok arrays in place.
    # - Call flag_major_mergers with the child's r_half and original ok,
    #   all parent distances, and the masked parent validity arrays.
    # - Store is_intact as corrected_ok and is_far & is_intact as apo_ok;
    #   store the helper's merger flag and return all three arrays.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    sf, _ = symlib.read_symfind(sim_dir)
    parents, accretion_snaps = find_parents(sim_dir)
    is_merged = np.zeros(len(sf), dtype=bool)
    corrected_ok = np.zeros(sf.shape, dtype=bool)
    apo_ok = np.zeros(sf.shape, dtype=bool)
    corrected_ok[0,:] = True
    apo_ok[0,:] = True
    snaps = np.arange(sf.shape[1])

    for i in range(1, len(sf)):
        dists, hosts_ok = [], []
        for j, accretion_snap in zip(parents[i], accretion_snaps[i]):
            if j == 0:
                dx = sf["x"][i]
                parent_ok = np.ones(sf.shape[1], dtype=bool)
            else:
                dx = sf["x"][i] - sf["x"][j]
                parent_ok = sf["ok"][j].copy()
            parent_ok &= snaps >= accretion_snap
            dists.append(np.sqrt(np.sum(dx**2, axis=1)))
            hosts_ok.append(parent_ok)

        intact, far, merged = flag_major_mergers(
            sf["r_half"][i], sf["ok"][i], dists, hosts_ok)
        corrected_ok[i] = intact
        apo_ok[i] = far & intact
        is_merged[i] = merged

    return is_merged, corrected_ok, apo_ok
    # End AI implementation.

def write_output(args, is_merger, corrected_ok, apo_ok):
    """ write_output writes an hdf5 file to the specified file name. If an
    existing hdf5 file with this name exists, the corresponding datasets
    are overwritten. The writer can assume no other processes
    are simultaneously writing to the same hdf5 file.

    It will have the format

    h001/ # One directory per halo. 001 corresponds to current_index in args
       is_merger
       corrected_ok
       apo_ok

    h010/
      # etc. There may only be one halo per file or there may be many

    Write to args["target_file"] under h%03d using args["current_index"],
    the host's index within its suite. Replace only the three named datasets
    in that group; preserve other datasets and groups. No attributes are
    currently specified, so existing attributes are preserved.

    is_merger is a boolean array of shape (n_halo,). corrected_ok and apo_ok
    are boolean arrays of shape (n_halo, n_snap). The halo axis matches the
    default read_symfind and read_rockstar outputs, including the main host.
    """
    # Begin AI implementation plan.
    # - Open target_file with h5py in append mode using a context manager.
    # - Create or obtain the h%03d group for current_index.
    # - Replace each of the three named datasets with the supplied boolean
    #   array, preserving unrelated datasets, groups, and existing attributes.
    # - Preserve attributes on replaced datasets by saving and restoring
    #   them when dataset deletion and recreation is necessary.
    # - Close the file on completion and propagate write errors.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    arrays = {"is_merger": is_merger, "corrected_ok": corrected_ok,
              "apo_ok": apo_ok}
    with h5py.File(args["target_file"], "a") as fp:
        group = fp.require_group("h%03d" % args["current_index"])
        for name, values in arrays.items():
            attrs = {}
            if name in group:
                dataset = group[name]
                if dataset.shape == values.shape and dataset.dtype == np.bool_:
                    dataset[...] = values
                    continue
                attrs = dict(dataset.attrs)
                del group[name]
            dataset = group.create_dataset(name, data=values, dtype=np.bool_)
            for key, value in attrs.items():
                dataset.attrs[key] = value
    # End AI implementation.

def get_sim_dirs(args):
    """ get_sim_dirs returns simulation directories in suite index order.

    If args["host_index"] is -1, return all hosts in args["suite"]. Otherwise
    return only that host's directory. Resolve paths under args["base_dir"].
    """
    # Begin AI implementation plan.
    # - Use symlib.n_hosts to determine the suite's host count.
    # - Select all indices in order for host_index == -1, or the single
    #   requested index otherwise.
    # - Resolve each directory with symlib.get_host_directory using base_dir,
    #   suite, and the selected index; return the resulting list.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    indices = range(symlib.n_hosts(args["suite"]))
    if args["host_index"] != -1:
        indices = [args["host_index"]]
    return [symlib.get_host_directory(args["base_dir"], args["suite"], i)
            for i in indices]
    # End AI implementation.
    
def parse_command_line():
    """ parse_command_line parses the command line and returns (args, ok).
    args is a dict with the following fields:

    "base_dir" - Base direcotry containing all the suites
    "suite" - Symphony suite name
    "host_index" - Index of the host within its suite. If -1, the script should
       run on all hosts.
    "target_file" - the hdf5 file where the files should be written.

    All four arguments are required named options, using their dictionary
    names: --base_dir PATH --suite NAME --host_index INDEX --target_file PATH.
    host_index is an integer and must be -1 or a valid index for the suite.
    No positional arguments or implicit argument defaults are used.

    ok is true if the command line could be parsed and false otherwise.
    """
    # Begin AI implementation plan.
    # - Parse the four required named options with argparse, accepting an
    #   integer for host_index and strings for the other values.
    # - Disable abbreviated option names so variable names are explicit.
    # - Handle parse failures by returning ({}, False), allowing main to
    #   print the error message and exit; let --help print help and exit 0.
    # - Validate the suite using symlib.n_hosts and require host_index to be
    #   -1 or within the suite's index range; return ({}, False) otherwise.
    # - Return the parsed dictionary and True on success. Leave catalogue
    #   and filesystem errors to the functions that read or write them.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--base_dir", required=True)
    parser.add_argument("--suite", required=True)
    parser.add_argument("--host_index", type=int, required=True)
    parser.add_argument("--target_file", required=True)
    try:
        args = vars(parser.parse_args())
    except SystemExit as err:
        if err.code == 0:
            raise
        return {}, False

    try:
        n_hosts = symlib.n_hosts(args["suite"])
    except ValueError as err:
        print(err, file=sys.stderr)
        return {}, False
    if args["host_index"] < -1 or args["host_index"] >= n_hosts:
        return {}, False
    return args, True
    # End AI implementation.

def print_error():
    """ print_error prints an error message to stderr
    """
    # Begin AI implementation plan.
    # - Print a usage line to sys.stderr listing all four required named
    #   options and their value placeholders.
    # - Explain that host_index must be -1 for all hosts or a valid suite
    #   index. Return normally; main is responsible for the failure exit.
    # End AI implementation plan.
    # Approved by Phil: yes
    # Begin AI implementation.
    print("Usage: find_mergers.py --base_dir PATH --suite NAME "
          "--host_index INDEX --target_file PATH", file=sys.stderr)
    print("host_index must be -1 for all hosts or a valid suite index.",
          file=sys.stderr)
    # End AI implementation.


def flag_major_mergers(r50, ok, dists, hosts_ok, min_streak_size=3):
    """ flag_major_mergers returns a series of flags indicating whether a
    subhalo is merged with a host based on its r50 and distances to all of its
    parents.
    - r50 is a length-N_snap array of the subhalo's r50 in pkpc
    - ok is a length-N_snap boolean array corresponding to the symfind "ok"
      field
    - dists is a list of length-N_snap arrays corresponding to the distances to
      each parent of the subhalo.
    # Begin AI specification: define parent validity supplied by the driver.
    - hosts_ok is a list of length-N_snap boolean arrays matching dists.
      Each array uses that parent's original Symfind ok, masked to False
      before the child's accretion onto it. The main host instead uses True
      at and after accretion. Invalid parents do not contribute to proximity.
    # End AI specification.
    Returns values are (is_intact, is_far, is_merged). is_intact is a
    length-N_snap boolean array indicating which snapshots the subhalo is
    intact and unmerged in, and is_far indicates which snapshots the subhalo is
    far enough away to get a reliable apocentre measurement. is_merged is true
    if the subhalo disrupts due to a full merger and not direct mass loss.

    A snapshot is flagged as valid if it is at/after the first valid snapshot
    in ok and is currently or in a future snapshot a member of a long
    contiguous streak of snapshots where its distance from every valid host
    is at least its own r50 during a snapshot which Symfind has
    flagged it as "ok". Streaks are considered long enough if they are >=
    min_streak_size in length or if it is the first streak of True values.
    (This is a complicated rule, but the basic idea is that flitting in-or-out
    of existence for a couple snapshots shouldn't invalidate a merger
    identification, but reappearing for a while should.)

    If there are no hosts, the original ok array is returned and no streak
    analysis is done.
    """

    n_snap = len(r50)
    
    if len(dists) == 0 or np.sum(ok) == 0:
        return ok, ok, False

    dists2 = [None]*len(dists)
    for i in range(len(dists)):
        dists2[i] = np.ones(n_snap)*np.inf
        dists2[i][hosts_ok[i]] = dists[i][hosts_ok[i]]
        
    # Begin AI edits: match the strict Symfind-1 overlap cut.
    # ok2 flags times when the halo is not too close to any host. You should
    # never be measuring apocentres when this is False.
    min_dist = np.min(dists2, axis=0)
    is_near = ok & (min_dist < r50)
    ok2 = ok & (~is_near)
    # End AI edits.

    # Find all the contiguous sequences of ok=True values
    streak_val, streak_edges = find_streaks(ok2)

    # Flag the streaks which are long enough to be considered (the first streak
    # is always long enough).
    streak_len = streak_edges[1:] - streak_edges[:-1]
    prev_streaks = np.cumsum(streak_val)
    streak_ok = (
        streak_val &
        ((prev_streaks <= 1) |
         (streak_len >= min_streak_size))
    )
    streak_idx = np.where(streak_ok)[0]

    if len(streak_idx) == 0:
        # Should never happen in real Symfind catalogues
        return np.zeros(n_snap, dtype=bool), ok2, True

    start = np.where(ok)[0][0]
    end = streak_edges[streak_idx[-1]+1]

    ok1 = np.zeros(n_snap, dtype=bool)
    ok1[start:end] = True

    is_merged = np.where(ok)[0][-1] > np.where(ok1)[0][-1]
    return ok1, ok2, is_merged    
    
def find_streaks(ok):
    """ find_streaks find all streaks of contiguous True and False values in
    the boolean numpy array ok. It returns (streak_values, streak_edges), where
    streak_values is an array giving the vlaue of each streak and streak_edges
    are the edges of each strak, i.e., a streak corresponds to
    ok[edges[i]: edges[i+1]]. 
    """
    if len(ok) == 0:
        return np.empty(0, dtype=bool), np.empty(0, dtype=int)
    
    n = len(ok)
    edges = np.where(ok[:-1] ^ ok[1:])[0] + 1
    edges = np.hstack([[0], edges, [n]])
    return ok[edges[:-1]], edges

def find_parents(sim_dir):
    """ find_parents finds all the haloes in a host's subhalo table which
    have ever hosted other subhaloes within the table. find_parents returns
    (parents, snaps), which are both lists with the same length as the subhalo
    table containing arrays with one element for each parent of the
    corresponding subhalo. parents contains the indices of all the parents
    ordered from least-massive parent to most-massive parent according to
    m_peak,pre. snaps contains the snapshots at which the subhalo was first
    accreted onto each parent.

    A subhalo, i, is a parent of another subhalo, j, if there is a snapshot, s,
    where j is inside i's Rockstar Rvir and the following conditions are true:
    - i is more massive than j
    - i has no parents prior to or during s
    - j has no parents at least as massive as i prior to or during s

    If a set of haloes have equal m_peak,pre, their mass ordering corresponds
    to their order within
    """
    rs, hist = symlib.read_rockstar(sim_dir)

    n = len(rs)

    parents = [[] for _ in range(n)]
    snaps = [[] for _ in range(n)]
    mpeak = hist["mpeak_pre"]
    mpeak_order = np.argsort(mpeak)[::-1]
    
    for snap in range(rs.shape[1]):
        # Indices of potential parents
        p_idx = np.where(
            rs["ok"][:,snap] & (hist["first_infall_snap"] > snap))[0]

        # A KD-tree is probably overkill here.
        tree = spatial.KDTree(rs["x"][:,snap])
        n_idx = tree.query_ball_point(
            rs["x"][p_idx,snap],
            rs["rvir"][p_idx,snap])

        for i_parent in mpeak_order:
            i = np.searchsorted(p_idx, i_parent)
            if i >= len(p_idx) or p_idx[i] != i_parent: continue
            
            for i_child in n_idx[i]:
                if (not rs["ok"][i_child,snap] or
                    i_child == i_parent or
                    mpeak[i_child] >= mpeak[i_parent] or
                    len(parents[i_parent]) > 0 or
                    hist["merger_snap"][i_child] <= snap):
                    continue
                
                largest_mpeak = 0.0
                if len(parents[i_child]) > 0:
                    largest_mpeak = mpeak[parents[i_child][-1]]

                if largest_mpeak < mpeak[i_parent]:
                    parents[i_child].append(i_parent)
                    snaps[i_child].append(snap)

    for i in range(n):
        if i != 0:
            parents[i].append(0)
            snaps[i].append(hist["merger_snap"][i])
        parents[i] = np.array(parents[i], dtype=int)
        snaps[i] = np.array(snaps[i], dtype=int)

    return parents, snaps


if __name__ == "__main__": main()
