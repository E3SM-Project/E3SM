"""
Unit tests for the seasonal, regional RCS design.

Run from this directory with:  python -m pytest -q
Needs numpy, scipy, xarray and netCDF4. No model output or CIME install is required.
"""

import json
import os

import numpy as np
import pytest
import xarray as xr
from scipy import stats

import rcs_perts
import rcs_stats


# --------------------------------------------------------------------------------------------------
# Multiple-testing correction
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("method,scipy_method", [("fdr", "bh"), ("by", "by")])
def test_adjust_pvalues_matches_scipy(method, scipy_method):
    rng = np.random.default_rng(0)
    p = np.concatenate([rng.uniform(size=200), rng.uniform(0, 1e-4, size=10)])
    ours = rcs_stats.adjust_pvalues(p, method)
    ref = stats.false_discovery_control(p, method=scipy_method)
    np.testing.assert_allclose(ours, ref, rtol=1e-12)


def test_adjust_pvalues_bonferroni_and_nan():
    p = np.array([0.001, np.nan, 0.5, 0.004])
    adj = rcs_stats.adjust_pvalues(p, "bonferroni")
    # NaN does not count toward m, so m = 3
    np.testing.assert_allclose(adj[[0, 2, 3]], [0.003, 1.0, 0.012])
    assert np.isnan(adj[1])


def test_single_small_pvalue_bh_equals_bonferroni():
    # With one signal and m-1 nulls, BH and Bonferroni reject at the same threshold
    m = 1000
    p = np.full(m, 0.9)
    p[0] = 0.009 / m
    for method in ("fdr", "bonferroni"):
        assert rcs_stats.adjust_pvalues(p, method)[0] <= 0.01
    p[0] = 0.011 / m
    for method in ("fdr", "bonferroni"):
        assert rcs_stats.adjust_pvalues(p, method)[0] > 0.01


# --------------------------------------------------------------------------------------------------
# Regions
# --------------------------------------------------------------------------------------------------
def test_bands_partition_the_sphere():
    lat = np.array([-90, -75, -60, -45, -30, 0, 29.9, 30, 59.9, 60, 90.0])
    masks = rcs_stats.region_masks(lat)
    bands = [n for n, _, _ in rcs_stats.DEFAULT_REGIONS if n != "global"]
    counts = sum(masks[n].astype(int) for n in bands)
    np.testing.assert_array_equal(counts, 1)
    assert masks["global"].all()
    assert masks["sh_midlat"][2] and masks["nh_polar"][-1]


def test_regional_means_skip_nan_columns():
    lat = np.array([-45.0, -45.0, 45.0, 45.0])
    area = np.array([1.0, 3.0, 1.0, 1.0])
    vals = np.array([2.0, np.nan, 4.0, 6.0])
    out = rcs_stats.regional_means(vals, area, rcs_stats.region_masks(lat))
    assert out["sh_midlat"] == pytest.approx(2.0)
    assert out["nh_midlat"] == pytest.approx(5.0)
    assert out["global"] == pytest.approx((2 + 4 + 6) / 3)
    assert np.isnan(out["tropics"])


def test_1000hpa_skip_only_with_bands():
    assert rcs_stats.region_skip_suffixes([("global", -90, 90)]) == ()
    assert rcs_stats.region_skip_suffixes(rcs_stats.DEFAULT_REGIONS) == ("_at_1000hPa",)


def test_empty_family_fails():
    assert rcs_stats.family_decision([]) == ("FAIL", 0)
    assert rcs_stats.family_decision([{"reject": False}]) == ("PASS", 0)


def test_small_but_different_samples_are_tested():
    # Tracer-sized means: allclose's absolute tolerance would call these identical
    rng = np.random.default_rng(1)
    a = 1e-10 * (1 + 0.01 * rng.standard_normal(16))
    b = 2e-10 * (1 + 0.01 * rng.standard_normal(16))
    for name in ("ks", "ttest"):
        res = rcs_stats.get_test(name, alpha=0.01).compare(a, b)
        assert res.get("reason") != "Samples identical"
        assert res["pvalue"] < 1e-6


def _family(run, base):
    records, missing, empty = rcs_stats.run_family_tests(run, base, alpha=0.01)
    return rcs_stats.family_decision(records, 0, len(missing))[0], records, empty


def test_family_without_valid_comparisons_fails():
    rng = np.random.default_rng(2)
    good = {("m01", "T", "global"): rng.standard_normal(8)}
    good_b = {("m01", "T", "global"): rng.standard_normal(8)}
    assert _family(good, good_b)[0] == "PASS"

    # One-member ensembles cannot be compared
    one = {k: v[:1] for k, v in good.items()}
    status, records, _ = _family(one, {k: v[:1] for k, v in good_b.items()})
    assert status == "FAIL" and not any(r["valid"] for r in records)

    # A run field that became all NaN
    nan_run = {**good, ("m01", "Q", "global"): np.full(8, np.nan)}
    nan_base = {**good_b, ("m01", "Q", "global"): rng.standard_normal(8)}
    assert _family(nan_run, nan_base)[0] == "FAIL"

    # Empty on both sides (e.g. a field that is all fill in a band) is left out, not a failure
    both = {**good, ("m01", "Q", "sh_polar"): np.full(8, np.nan)}
    both_b = {**good_b, ("m01", "Q", "sh_polar"): np.full(8, np.nan)}
    status, _, empty = _family(both, both_b)
    assert status == "PASS" and empty == [("m01", "Q", "sh_polar")]

    # A sample on one side only: the run stopped writing a field, or wrote one with no baseline
    extra = {("m01", "Q", "global"): rng.standard_normal(8)}
    assert _family(good, {**good_b, **extra})[0] == "FAIL"
    assert _family({**good, **extra}, good_b)[0] == "FAIL"


# --------------------------------------------------------------------------------------------------
# Seeds and yaml preparation
# --------------------------------------------------------------------------------------------------
def test_seeds_disjoint_between_roles_and_seasons():
    h = "0123456789abcdef"
    base = set(rcs_perts.ensemble_seeds(h, "baseline", "m01", 64).values())
    test = set(rcs_perts.ensemble_seeds(h, "test", "m01", 64).values())
    summer = set(rcs_perts.ensemble_seeds(h, "test", "m07", 64).values())
    assert not base & test and not test & summer
    assert all(0 < s < rcs_perts.SEED_MAX for s in base | test)
    # Reproducible
    assert rcs_perts.member_seed(h, "test", "m01", 5) == rcs_perts.member_seed(h, "test", "m01", 5)


INPUT_YAML = """\
initial_conditions:
  perturbed_fields: [T_mid]
  perturbation_random_seed: 0
  generate_perturbation_random_seed: false
scorpio:
  output_yaml_files: [./data/monthly_average.yaml]
"""

OUTPUT_YAML = """\
filename_prefix: case.scream.h
averaging_type: average
fields:
  physics_pg2:
    field_names: [T_2m]
output_control:
  frequency: 1
  frequency_units: nmonths
checkpoint_control:
  frequency: 5
  frequency_units: ndays
"""


def test_prepare_instance_yamls(tmp_path):
    inp = tmp_path / "scream_input.yaml"
    out = tmp_path / "monthly_average.yaml"
    inp.write_text(INPUT_YAML)
    out.write_text(OUTPUT_YAML)
    seeds = {1: 111, 2: 222}

    # Call twice, as run_phase does once per season, to check suffixes do not stack
    rcs_perts.prepare_instance_yamls(str(inp), str(out), seeds, tag="m07")
    rcs_perts.prepare_instance_yamls(str(inp), str(out), seeds, tag="m01", freq=10,
                                     freq_units="ndays")

    i2 = (tmp_path / "scream_input.yaml_0002").read_text()
    assert "perturbation_random_seed: 222" in i2
    assert "monthly_average.yaml_0002]" in i2
    o2 = (tmp_path / "monthly_average.yaml_0002").read_text()
    assert "filename_prefix: case.scream_m01_0002.h" in o2
    # Only output_control changes; checkpoint_control keeps its frequency
    assert "output_control:\n  frequency: 10\n  frequency_units: ndays" in o2
    assert "checkpoint_control:\n  frequency: 5\n  frequency_units: ndays" in o2


# --------------------------------------------------------------------------------------------------
# End to end on synthetic EAMxx-like output
# --------------------------------------------------------------------------------------------------
NCOL = 400
N_CHUNKS = 4


def _grid():
    # Equal-area-ish column layout: uniform in sin(lat)
    rng = np.random.default_rng(1)
    lat = np.degrees(np.arcsin(rng.uniform(-1, 1, NCOL)))
    area = np.full(NCOL, 4 * np.pi / NCOL)
    return lat, area


# pylint: disable=too-many-arguments, too-many-positional-arguments
def _write_ensemble(directory, tag, n_mem, seed, shift_fn=None, spinup_offset=5.0):
    """Write N_CHUNKS single-snapshot files per member for variables T and Q."""
    os.makedirs(directory, exist_ok=True)
    lat, area = _grid()
    rng = np.random.default_rng(seed)
    for inst in range(1, n_mem + 1):
        member_noise = rng.normal(size=NCOL)
        for chunk in range(N_CHUNKS):
            # The first chunk carries a large deterministic spin-up offset that must be discarded
            offset = spinup_offset if chunk == 0 else 0.0
            t = 280 + 20 * np.cos(np.radians(lat)) + offset + member_noise + rng.normal(size=NCOL)
            q = 0.01 + 0.001 * rng.normal(size=NCOL)
            if shift_fn is not None:
                t = t + shift_fn(lat)
            ds = xr.Dataset(
                {
                    "T": (("time", "ncol"), t[None, :]),
                    "Q": (("time", "ncol"), q[None, :]),
                    "lat": (("ncol",), lat),
                    "area": (("ncol",), area),
                },
                coords={"time": [10.0 * (chunk + 1)]},
            )
            name = f"case.scream_{tag}_{inst:04d}.h.AVERAGE.ndays_x10.2010-{chunk:02d}.nc"
            ds.to_netcdf(os.path.join(directory, name))


def _run(tmp_path, run_shift=None, n_mem=12, run_spinup=5.0):
    base, run = tmp_path / "base", tmp_path / "run"
    for k, tag in enumerate(("m01", "m07")):
        _write_ensemble(base, tag, n_mem, seed=100 + k)
        _write_ensemble(run, tag, n_mem, seed=200 + k, shift_fn=run_shift if tag == "m07" else None,
                        spinup_offset=run_spinup)
    comments, status = rcs_stats.run_seasonal_comparison(
        str(run), str(base), ["m01", "m07"], n_discard=1
    )
    with open(run / "rcs_seasonal_results.json", encoding="utf-8") as f:
        results = json.load(f)
    return comments, status, results


def test_end_to_end_null_passes(tmp_path):
    comments, status, results = _run(tmp_path)
    assert status == "PASS", comments
    # 2 vars x 2 seasons x 6 regions x 2 tests
    assert results["summary"]["n_subtests"] == 48
    assert results["ensembles"]["m01"]["run_snapshots_kept"] == [N_CHUNKS - 1]


def test_end_to_end_spinup_is_discarded(tmp_path):
    # A different spin-up transient on the run side must not matter once it is discarded
    comments, status, _ = _run(tmp_path, run_spinup=50.0)
    assert status == "PASS", comments


def test_end_to_end_compensating_band_shift(tmp_path):
    # Warm the NH midlatitudes and cool the SH midlatitudes by the same area-weighted amount.
    # The global mean barely moves, the bands do.
    def shift(lat):
        return np.where((lat >= 30) & (lat < 60), 1.5, 0.0) - np.where(
            (lat >= -60) & (lat < -30), 1.5, 0.0
        )

    comments, status, results = _run(tmp_path, run_shift=shift)
    assert status == "FAIL", comments
    rejected = {
        (d["season"], d["variable"], d["region"]) for d in results["details"] if d["reject"]
    }
    assert ("m07", "T", "nh_midlat") in rejected
    assert ("m07", "T", "sh_midlat") in rejected
    assert not any(r[0] == "m01" for r in rejected)


# --------------------------------------------------------------------------------------------------
# Regions in the monthly design
# --------------------------------------------------------------------------------------------------
def _write_monthly(directory, n_mem, seed, shift_fn=None, n_months=6, q_nan_below=None):
    """
    Write one monthly-mean file per member per month, legacy file naming.

    With q_nan_below set, a second field Q is written that is NaN south of that latitude.
    """
    os.makedirs(directory, exist_ok=True)
    lat, area = _grid()
    rng = np.random.default_rng(seed)
    for inst in range(1, n_mem + 1):
        for month in range(n_months):
            t = 280 + 20 * np.cos(np.radians(lat)) + rng.normal(size=NCOL)
            if shift_fn is not None:
                t = t + shift_fn(lat)
            ds = xr.Dataset(
                {
                    "T": (("time", "ncol"), t[None, :]),
                    "lat": (("ncol",), lat),
                    "area": (("ncol",), area),
                },
                coords={"time": [30.0 * (month + 1)]},
            )
            if q_nan_below is not None:
                q = 1.0 + 0.1 * rng.normal(size=NCOL)
                q[lat < q_nan_below] = np.nan
                ds["Q"] = (("time", "ncol"), q[None, :])
            name = f"case.scream_{inst:04d}.h.AVERAGE.nmonths_x1.2010-{month + 1:02d}.nc"
            ds.to_netcdf(os.path.join(directory, name))


def _compensating_shift(lat):
    # The two bands have equal area on the sphere, so the global mean barely moves
    return np.where((lat >= 30) & (lat < 60), 1.5, 0.0) - np.where(
        (lat >= -60) & (lat < -30), 1.5, 0.0
    )


@pytest.mark.parametrize("regions,expect", [(None, "PASS"),
                                            (rcs_stats.DEFAULT_REGIONS, "FAIL")])
def test_monthly_design_regions_catch_cancelling_change(tmp_path, regions, expect):
    base, run = tmp_path / "base", tmp_path / "run"
    _write_monthly(base, 8, seed=1)
    _write_monthly(run, 8, seed=2, shift_fn=_compensating_shift)
    pattern = "*.scream_????.h.AVERAGE.*.nc"
    comments, status = rcs_stats.run_stats_comparison(
        str(run), str(base), run_file_pattern=pattern, base_file_pattern=pattern,
        regions=regions,
    )
    assert status == expect, comments
    if regions is not None:
        with open(run / "ks_test_results.json", encoding="utf-8") as f:
            failed = set(json.load(f)["failed_variables"])
        assert {"T|nh_midlat", "T|sh_midlat"} <= failed
        assert "T|tropics" not in failed


@pytest.mark.parametrize("base_nan,expect", [(-90.0, "FAIL"), (-60.0, "PASS")])
def test_monthly_regions_band_lost_in_run(tmp_path, base_nan, expect):
    # Run Q is all NaN in sh_polar. That fails when the baseline band has data, and the band is
    # left out when it is empty on both sides.
    base, run = tmp_path / "base", tmp_path / "run"
    _write_monthly(base, 8, seed=1, q_nan_below=base_nan)
    _write_monthly(run, 8, seed=2, q_nan_below=-60.0)
    pattern = "*.scream_????.h.AVERAGE.*.nc"
    comments, status = rcs_stats.run_stats_comparison(
        str(run), str(base), run_file_pattern=pattern, base_file_pattern=pattern,
        regions=rcs_stats.DEFAULT_REGIONS,
    )
    assert status == expect, comments
    with open(run / "ks_test_results.json", encoding="utf-8") as f:
        out = json.load(f)
    if expect == "FAIL":
        assert "Q|sh_polar" in out["invalid_details"]
    else:
        assert out["empty_subtests"] == ["Q|sh_polar"] and not out["invalid_details"]


def _drop_var_from_member(directory, inst, var):
    """Rewrite every file of one member without var, as if the member stopped writing it."""
    for name in os.listdir(directory):
        if f"_{inst}.h." in name:
            path = os.path.join(directory, name)
            with xr.open_dataset(path) as ds:
                ds = ds.drop_vars(var).load()
            ds.to_netcdf(path)


def test_seasonal_member_missing_field_fails(tmp_path):
    base, run = tmp_path / "base", tmp_path / "run"
    for k, tag in enumerate(("m01", "m07")):
        _write_ensemble(base, tag, 12, seed=100 + k)
        _write_ensemble(run, tag, 12, seed=200 + k)
    _drop_var_from_member(run, "0002", "Q")
    comments, status = rcs_stats.run_seasonal_comparison(
        str(run), str(base), ["m01", "m07"], n_discard=1
    )
    assert status == "FAIL", comments
    assert "run m01 Q: members 0002" in comments


def test_monthly_member_missing_field_fails(tmp_path):
    base, run = tmp_path / "base", tmp_path / "run"
    _write_monthly(base, 8, seed=1, q_nan_below=-90.0)
    _write_monthly(run, 8, seed=2, q_nan_below=-90.0)
    _drop_var_from_member(run, "0002", "Q")
    pattern = "*.scream_????.h.AVERAGE.*.nc"
    comments, status = rcs_stats.run_stats_comparison(
        str(run), str(base), run_file_pattern=pattern, base_file_pattern=pattern,
        regions=[("global", -90.0, 90.0)],
    )
    assert status == "FAIL", comments
    with open(run / "ks_test_results.json", encoding="utf-8") as f:
        assert "Q" in json.load(f)["invalid_details"]


def test_monthly_regions_ignore_time_bnds(tmp_path):
    # EAMxx averaged output carries time_bnds(time, dim2), which has no columns to average
    base, run = tmp_path / "base", tmp_path / "run"
    _write_monthly(base, 8, seed=1)
    _write_monthly(run, 8, seed=2)
    for directory in (base, run):
        for name in os.listdir(directory):
            path = os.path.join(directory, name)
            with xr.open_dataset(path) as ds:
                ds = ds.load()
            t = float(ds["time"][0])
            ds["time_bnds"] = (("time", "dim2"), [[t - 30.0, t]])
            ds.to_netcdf(path)
    pattern = "*.scream_????.h.AVERAGE.*.nc"
    comments, status = rcs_stats.run_stats_comparison(
        str(run), str(base), run_file_pattern=pattern, base_file_pattern=pattern,
        regions=[("global", -90.0, 90.0)],
    )
    assert status == "PASS", comments


def _seasonal_pair(tmp_path, n_mem=12):
    base, run = tmp_path / "base", tmp_path / "run"
    for k, tag in enumerate(("m01", "m07")):
        _write_ensemble(base, tag, n_mem, seed=100 + k)
        _write_ensemble(run, tag, n_mem, seed=200 + k)
    return run, base


def _compare_seasonal(run, base):
    return rcs_stats.run_seasonal_comparison(
        str(run), str(base), ["m01", "m07"], n_discard=1, n_chunks=N_CHUNKS
    )


def test_windows_complete_and_matching_pass(tmp_path):
    run, base = _seasonal_pair(tmp_path)
    comments, status = _compare_seasonal(run, base)
    assert status == "PASS", comments


def test_missing_final_chunk_fails(tmp_path):
    # Without the last chunk the retained mean covers 20 days instead of 30
    run, base = _seasonal_pair(tmp_path)
    os.remove(run / f"case.scream_m07_0003.h.AVERAGE.ndays_x10.2010-{N_CHUNKS - 1:02d}.nc")
    comments, status = _compare_seasonal(run, base)
    assert status == "FAIL", comments
    assert f"m07 run 0003: {N_CHUNKS - 1} averaging snapshots, expected {N_CHUNKS}" in comments


def test_baseline_with_other_cadence_fails(tmp_path):
    # Same number of chunks, but the baseline averaged over 5-day windows
    run, base = _seasonal_pair(tmp_path)
    for name in os.listdir(base):
        path = os.path.join(base, name)
        with xr.open_dataset(path, decode_times=False) as ds:
            ds = ds.load()
        ds = ds.assign_coords(time=ds["time"] / 2.0)
        ds.to_netcdf(path)
    comments, status = _compare_seasonal(run, base)
    assert status == "FAIL", comments
    assert "differ from" in comments


def test_seasonal_missing_member_fails(tmp_path):
    run, base = _seasonal_pair(tmp_path)
    for name in os.listdir(run):
        if "_0005.h." in name:
            os.remove(run / name)
    members = [f"{i:04d}" for i in range(1, 13)]
    comments, status = rcs_stats.run_seasonal_comparison(
        str(run), str(base), ["m01", "m07"], n_discard=1, n_chunks=N_CHUNKS,
        expected_members={"run": members, "baseline": {"m01": members, "m07": members}},
    )
    assert status == "FAIL", comments
    assert "run m01: members 0005" in comments


def test_monthly_field_missing_from_first_member_fails(tmp_path):
    base, run = tmp_path / "base", tmp_path / "run"
    _write_monthly(base, 8, seed=1, q_nan_below=-90.0)
    _write_monthly(run, 8, seed=2, q_nan_below=-90.0)
    _drop_var_from_member(run, "0001", "Q")
    pattern = "*.scream_????.h.AVERAGE.*.nc"
    for regions in (None, [("global", -90.0, 90.0)]):
        comments, status = rcs_stats.run_stats_comparison(
            str(run), str(base), run_file_pattern=pattern, base_file_pattern=pattern,
            regions=regions,
        )
        assert status == "FAIL", comments
        with open(run / "ks_test_results.json", encoding="utf-8") as f:
            assert "Q" in json.load(f)["invalid_details"]


def test_windows_with_another_start_date_fail(tmp_path):
    # EAMxx writes days since the case start, so Jan 1 and Jan 15 starts give equal offsets
    run, base = _seasonal_pair(tmp_path)
    for directory, units in ((run, "days since 2010-01-01"), (base, "days since 2010-01-15")):
        for name in os.listdir(directory):
            path = os.path.join(directory, name)
            with xr.open_dataset(path, decode_times=False) as ds:
                ds = ds.load()
            ds["time"].attrs.update(units=units, calendar="noleap")
            ds.to_netcdf(path)
    comments, status = _compare_seasonal(run, base)
    assert status == "FAIL", comments
    assert "time units/calendar" in comments
