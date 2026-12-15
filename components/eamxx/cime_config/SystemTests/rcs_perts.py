"""
Perturbation functions for RCS system test.
"""

import hashlib
import os
import re
import shutil


def duplicate_yaml_file(yaml_file, num_copies):
    """Duplicate a YAML file into multiple copies with four-digit suffixes."""

    if not os.path.isfile(yaml_file):
        raise FileNotFoundError(f"The file {yaml_file} does not exist.")

    for i in range(1, num_copies + 1):
        new_file = f"{yaml_file}_{i:04d}"
        shutil.copyfile(yaml_file, new_file)


def update_yaml_file(yaml_file, seed, pert_out):
    """Update YAML input and output files with perturbation details."""

    # Read the file content
    with open(yaml_file, "r", encoding="utf-8") as file:
        lines = file.readlines()

    if pert_out == "pert":
        found_seed = False
        found_output = False
        new_lines = []

        # Process each line
        for line in lines:
            if line.strip().startswith("perturbation_random_seed:"):
                # replace perturbation_random_seed: 0
                #    with perturbation_random_seed: {seed}
                new_lines.append(
                    line.replace(
                        "perturbation_random_seed: 0",
                        f"perturbation_random_seed: {seed}",
                    )
                )
                found_seed = True
            elif "monthly_average.yaml" in line.strip():
                # replace "monthly_average.yaml"
                #    with "monthly_average.yaml_{seed:04d}"
                new_lines.append(
                    line.replace(
                        "monthly_average.yaml",
                        f"monthly_average.yaml_{seed:04d}"
                    )
                )
                found_output = True
            else:
                new_lines.append(line)

        if not found_seed:
            raise ValueError(f"'perturbation_random_seed' NOT in {yaml_file}")
        if not found_output:
            raise ValueError(f"'monthly_average.yaml' NOT in {yaml_file}")

        # Write back to file
        with open(yaml_file, "w", encoding="utf-8") as file:
            file.writelines(new_lines)

    elif pert_out == "out":
        # Track if we found and updated required fields
        found_prefix = False

        new_lines = []
        # Process each line
        for line in lines:
            if line.strip().startswith("filename_prefix:"):
                # replace ".scream" with ".scream_{seed:04d}"
                new_lines.append(line.replace(
                    ".scream", f".scream_{seed:04d}"))
                found_prefix = True
            else:
                new_lines.append(line)

        if not found_prefix:
            raise ValueError(f"Couldn't find 'filename_prefix' in {yaml_file}")

        # Write the new lines back to file
        with open(yaml_file, "w", encoding="utf-8") as file:
            file.writelines(new_lines)


# --------------------------------------------------------------------------------------------------
# Disjoint, reproducible seeds
#
# The legacy setup gives member i the seed i in every run, so the baseline ensemble and the test
# ensemble start from exactly the same perturbations. With the same code on both sides the two
# samples are then identical member by member, and the statistical test is answering a different
# question than intended. Here the seed depends on the source commit, the role of the run
# (baseline or test), the season and the member, so the two sides never share a seed, even when
# they are built from the same commit.
# --------------------------------------------------------------------------------------------------
# EAMxx adds the column GID and the level index to the seed in signed 32-bit arithmetic
# (share/field/utils/perturb.cpp), so seeds stay below 2**30. That leaves about 1e9 of headroom
# for GID + level, far more than any grid uses.
SEED_MAX = 2**30


def member_seed(git_hash, role, tag, inst):
    """
    Return a positive seed below SEED_MAX (2**30) for one ensemble member.

    Args:
        git_hash: source commit (any string; 'unknown' is fine but loses daily variation)
        role: 'baseline' or 'test'
        tag: season tag such as 'm01', or '' for a single-season run
        inst: 1-based instance number
    """
    text = f"rcs:{git_hash}:{role}:{tag}:{int(inst):04d}"
    seed = int(hashlib.sha256(text.encode("utf-8")).hexdigest()[:8], 16) % SEED_MAX
    return seed if seed > 0 else 1


def ensemble_seeds(git_hash, role, tag, n_inst):
    """Return {inst: seed} for instances 1..n_inst; raises if two members collide."""
    seeds = {i: member_seed(git_hash, role, tag, i) for i in range(1, n_inst + 1)}
    if len(set(seeds.values())) != n_inst:
        raise ValueError(f"Seed collision within ensemble {role}/{tag}: {seeds}")
    return seeds


# --------------------------------------------------------------------------------------------------
# Per-instance YAML preparation
# --------------------------------------------------------------------------------------------------
_SEED_RE = re.compile(r"^(\s*perturbation_random_seed:\s*)(-?\d+)(.*)$")


def _set_seed(lines, seed, out_yaml_name, inst):
    """Set the perturbation seed and point the input yaml at this instance's output yaml."""
    found_seed = found_output = False
    new_lines = []
    for line in lines:
        match = _SEED_RE.match(line.rstrip("\n"))
        if match:
            line = f"{match.group(1)}{seed}{match.group(3)}\n"
            found_seed = True
        elif out_yaml_name in line:
            line = line.replace(out_yaml_name, f"{out_yaml_name}_{inst:04d}")
            found_output = True
        new_lines.append(line)
    if not found_seed:
        raise ValueError("'perturbation_random_seed' not found in input yaml")
    if not found_output:
        raise ValueError(f"'{out_yaml_name}' not found in input yaml")
    return new_lines


def _set_output(lines, inst, tag=None, freq=None, freq_units=None):
    """
    Give this instance (and season) a unique filename prefix, and optionally change the
    averaging frequency inside the output_control block.
    """
    label = f"{tag}_{inst:04d}" if tag else f"{inst:04d}"
    found_prefix = False
    found_freq = freq is None
    found_units = freq_units is None
    block_indent = None
    new_lines = []
    for line in lines:
        stripped = line.strip()
        indent = len(line) - len(line.lstrip())

        # Track whether we are inside the output_control block
        if stripped.startswith("output_control:"):
            block_indent = indent
        elif block_indent is not None and stripped and indent <= block_indent:
            block_indent = None

        if stripped.startswith("filename_prefix:"):
            line = line.replace(".scream", f".scream_{label}", 1)
            found_prefix = True
        elif block_indent is not None and freq is not None and stripped.startswith("frequency:"):
            line = f"{line[:indent]}frequency: {freq}\n"
            found_freq = True
        elif (block_indent is not None and freq_units is not None
              and stripped.startswith("frequency_units:")):
            line = f"{line[:indent]}frequency_units: {freq_units}\n"
            found_units = True
        new_lines.append(line)

    if not found_prefix:
        raise ValueError("'filename_prefix' not found in output yaml")
    if not (found_freq and found_units):
        raise ValueError("output_control frequency/frequency_units not found in output yaml")
    return new_lines


# pylint: disable=too-many-arguments, too-many-positional-arguments
def prepare_instance_yamls(input_yaml, output_yaml, seeds, tag=None, freq=None,
                           freq_units=None):
    """
    Write <input_yaml>_NNNN and <output_yaml>_NNNN for every instance in seeds.

    Copies are always made fresh from the base files, so calling this once per season does not
    stack suffixes from an earlier call.

    Args:
        input_yaml: path to the base scream_input.yaml
        output_yaml: path to the base output yaml (e.g. monthly_average.yaml)
        seeds: {inst: seed}
        tag: season tag added to the output filename prefix, or None
        freq, freq_units: new output_control averaging window, or None to keep the base value
    """
    for path in (input_yaml, output_yaml):
        if not os.path.isfile(path):
            raise FileNotFoundError(f"The file {path} does not exist.")

    with open(input_yaml, "r", encoding="utf-8") as f:
        in_lines = f.readlines()
    with open(output_yaml, "r", encoding="utf-8") as f:
        out_lines = f.readlines()
    out_name = os.path.basename(output_yaml)

    for inst, seed in sorted(seeds.items()):
        with open(f"{input_yaml}_{inst:04d}", "w", encoding="utf-8") as f:
            f.writelines(_set_seed(in_lines, seed, out_name, inst))
        with open(f"{output_yaml}_{inst:04d}", "w", encoding="utf-8") as f:
            f.writelines(_set_output(out_lines, inst, tag, freq, freq_units))
