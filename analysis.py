"""Reproduce tabular analyses and plot panels for the 2024 maize greenhouse study."""
from argparse import ArgumentParser
import json
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd

PLANTING_DATE = pd.Timestamp("2024-07-15")
DICE_THRESHOLD = 0.70
MIN_DAILY_PAIRS = 3
LEAF_ANGLE_COMPARISON_DAP = 47
PHYLLOTAXY_DAP = 22
SKELETON_LAST_DAP = 50

KEYS = ["Genotype", "Rep", "Date"]
SESSION_PATTERN = r"(?P<Genotype>[A-Za-z0-9]+)-(?P<Rep>\d+)_(?P<Date>\d{4}-\d{2}-\d{2})"
ALIASES = {"DK8": "DK8F196", "F196": "W22", "MO17": "Mo17", "Va59": "VA59"}
VOXEL_COLUMNS = ["total_voxels", "surface_voxels", "projection_count"]
ANGLE_PAIR = ["greenhouse_angle_deg", "field_angle_deg"]


def session_keys(labels):
    keys = labels.str.extract(SESSION_PATTERN)
    keys["Date"] = pd.to_datetime(keys["Date"])
    keys["DAP"] = (keys["Date"] - PLANTING_DATE).dt.days
    return keys


def imaging_records(data):
    records = pd.read_csv(data / "rembghwx.csv")
    labels = records["rel_path"].str.split("/", n=2, expand=True)
    records[["session", "view"]] = labels.iloc[:, :2]
    records = records[~records["session"].str.contains("empty", na=False)].copy()
    return records.join(session_keys(records["session"])).dropna(subset=KEYS)


def load_dice(path):
    with path.open(encoding="utf-8") as stream:
        lines = [line.strip() for line in stream if line.strip()]
    if len(lines) % 2:
        raise ValueError(f"{path.name} must alternate between a path and a Dice score.")
    sessions = [
        PurePosixPath(line.strip("- ").replace("\\", "/")).parent.name
        for line in lines[::2]
    ]
    scores = pd.Series([float(value) for value in lines[1::2]], index=sessions, name="dice")
    if not scores.index.is_unique:
        raise ValueError(f"{path.name} contains repeated reconstruction session identifiers.")
    return scores


def load_voxels(data, side_view_days, dice):
    raw = pd.read_csv(data / "voxel_statisticsx.csv")
    raw = raw.join(session_keys(raw["sample_name"]))
    raw["dice"] = raw["sample_name"].map(dice)
    raw[VOXEL_COLUMNS] = raw[VOXEL_COLUMNS].apply(pd.to_numeric, errors="coerce")
    matched = raw.merge(side_view_days, on=KEYS, validate="many_to_one")
    return raw, matched[matched["dice"].ge(DICE_THRESHOLD)].copy()


def load_anthesis(data):
    greenhouse = pd.read_csv(data / "anthesis.csv")
    greenhouse[["Genotype", "Rep"]] = greenhouse["Unnamed: 0"].str.split("-", n=1, expand=True)
    greenhouse["Genotype"] = greenhouse["Genotype"].replace(ALIASES)
    dates = pd.to_datetime(greenhouse["Anthesis"], format="%m/%d/%Y", errors="coerce")
    trial_dates = dates.where(dates.dt.year.eq(PLANTING_DATE.year))
    greenhouse["DAP"] = (trial_dates - PLANTING_DATE).dt.days
    grouped = greenhouse.groupby("Genotype")["DAP"].agg(["min", "max", "mean"]).reset_index()
    grouped = grouped.dropna(subset=["mean"]).sort_values("mean")

    field = pd.read_csv(data / "fieldanthesis.csv").rename(columns={"GenotypeID": "Genotype"})
    field["Genotype"] = field["Genotype"].replace(ALIASES)
    field["DaysToPollen"] = pd.to_numeric(field["DaysToPollen"], errors="coerce")
    field = field.groupby("Genotype", as_index=False)["DaysToPollen"].mean()
    pairs = grouped[["Genotype", "mean"]].rename(columns={"mean": "DAP"}).merge(
        field, on="Genotype", validate="one_to_one"
    ).dropna(subset=["DAP", "DaysToPollen"])
    return grouped, pairs


def load_biomass(data):
    biomass = pd.read_excel(data / "genotype20GICdryweight.xlsx").rename(columns={"rep": "Rep"})
    biomass["Genotype"] = biomass["Genotype"].str.strip().replace(ALIASES)
    biomass["Rep"] = biomass["Rep"].astype("string")
    excluded = (
        (biomass["Genotype"].eq("B73") & biomass["Rep"].eq("3"))
        | (biomass["Genotype"].eq("DK8F196") & biomass["Rep"].isin(["1", "3"]))
    )
    biomass = biomass.loc[~excluded].copy()
    organs = ["Stem", "Leaf", "Cob"]
    biomass[organs] = biomass[organs].apply(pd.to_numeric, errors="coerce")
    biomass["stem_leaf_mass_g"] = biomass["Stem"] + biomass["Leaf"]
    biomass["total_mass_g"] = biomass["stem_leaf_mass_g"] + biomass["Cob"]
    means = biomass.groupby("Genotype", as_index=False)[organs].mean()
    means = means.assign(total_mass_g=means["Stem"] + means["Leaf"] + means["Cob"])
    return biomass, means.sort_values("total_mass_g")


def peak_biomass_pairs(voxels, biomass):
    candidates = voxels.dropna(subset=["total_voxels"]).copy()
    candidates["Genotype"] = candidates["Genotype"].replace(ALIASES)
    # Retain the date of the maximum. Use the first date if a plant has a tie.
    peaks = candidates.sort_values(["total_voxels", "Date", "sample_name"], ascending=[False, True, True])
    peaks = peaks.drop_duplicates(["Genotype", "Rep"])[
        KEYS + ["DAP", "sample_name", "dice", "total_voxels"]
    ]
    return biomass.merge(peaks, on=["Genotype", "Rep"], validate="one_to_one").sort_values(
        ["Genotype", "Rep"]
    )


def read_leaf_triplets(path):
    rows = np.full((len(lines := path.read_text(encoding="utf-8").splitlines()), 66), np.nan)
    for index, line in enumerate(lines):
        try:
            values = [float(value) for value in line.strip().split("\t")][:66]
        except ValueError:
            # Invalid rows occupy a position in the aligned session list.
            continue
        rows[index, :len(values)] = values
    return rows


def load_skeleton_traits(data, side_view_days, dice, *, harmonize_image_keys=True):
    names = pd.Series((data / "plants.txt").read_text(encoding="utf-8").splitlines(), name="sample_name")
    triplets = read_leaf_triplets(data / "20ic" / "angles.txt")
    if len(names) != len(triplets) or not names.is_unique:
        raise ValueError("plants.txt and 20ic/angles.txt must have one aligned row per unique session.")
    observations = names.to_frame().join(session_keys(names))
    heights, theta, phi = triplets[:, 0::3], triplets[:, 1::3], triplets[:, 2::3]
    adjacent_phi = 180 - np.abs((np.diff(phi, axis=1) % 360) - 180)
    observations["mean_leaf_angle_deg"] = pd.DataFrame(theta).mean(axis=1)
    observations["upper_leaf_angle_deg"] = [
        valid[-4:].mean() if (valid := row[~np.isnan(row)]).size else np.nan for row in theta
    ]
    observations["phyllotaxy_deg"] = [
        np.median(valid[:4]) if (valid := row[~np.isnan(row)]).size else np.nan for row in adjacent_phi
    ]
    distances = np.full(len(heights), np.nan)
    for row_number, row in enumerate(heights):
        valid = np.flatnonzero(~np.isnan(row))
        if len(valid) > 1 and valid[0] == 0:
            last = valid[-1]
            distances[row_number] = (row[last] - row[0]) * 100 / last
    observations["internode_distance_cm"] = distances
    observations["dice"] = observations["sample_name"].map(dice)
    observations["Genotype"] = observations["Genotype"].replace(ALIASES)
    matching = side_view_days
    if harmonize_image_keys:
        matching = side_view_days.assign(Genotype=side_view_days["Genotype"].replace(ALIASES)).drop_duplicates()
    observations = observations.merge(matching, on=KEYS, validate="many_to_one")
    return observations.loc[
        observations["dice"].ge(DICE_THRESHOLD) & observations["DAP"].le(SKELETON_LAST_DAP)
    ].sort_values(KEYS)


def leaf_angle_correlations(data, skeleton):
    field = pd.read_csv(data / "fieldleafangel.csv").rename(
        columns={"GenotypeID": "Genotype", "leaf angle": "field_angle_deg"}
    )
    field["Genotype"] = field["Genotype"].replace(ALIASES)
    field["field_angle_deg"] = pd.to_numeric(field["field_angle_deg"], errors="coerce")
    field = field.groupby("Genotype", as_index=False)["field_angle_deg"].mean()

    required = ["mean_leaf_angle_deg", "internode_distance_cm", "phyllotaxy_deg"]
    eligible = skeleton.dropna(subset=required)
    greenhouse = (
        eligible.groupby(["Genotype", "Date", "DAP"], as_index=False)["upper_leaf_angle_deg"]
        .mean()
        .rename(columns={"upper_leaf_angle_deg": "greenhouse_angle_deg"})
    )
    pairs = greenhouse.merge(field, on="Genotype", validate="many_to_one").dropna(subset=ANGLE_PAIR)
    summary = []
    for dap, day in pairs.groupby("DAP"):
        r = day[ANGLE_PAIR[0]].corr(day[ANGLE_PAIR[1]]) if len(day) >= MIN_DAILY_PAIRS else np.nan
        summary.append((dap, day["Date"].iat[0], len(day), r))
    daily = pd.DataFrame(summary, columns=["DAP", "Date", "n_pairs", "pearson_r"])
    comparison = pairs.loc[pairs["DAP"].eq(LEAF_ANGLE_COMPARISON_DAP)].copy()
    return daily, comparison


def save_table(output, name, frame):
    frame.to_csv(output / f"{name}.csv", index=False)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Directory with the study input files")
    parser.add_argument("--output-dir", type=Path, default=Path("results"), help="Directory for figures and tables")
    parser.add_argument("--figures", type=int, choices=range(2, 8), nargs="+", default=list(range(2, 8)))
    parser.add_argument("--usetex", action="store_true", help="Render with the LaTeX Times font used in the manuscript")
    args = parser.parse_args()
    data, output = args.data_dir, args.output_dir
    figures = set(args.figures)
    output.mkdir(parents=True, exist_ok=True)

    import figures as plots

    plots.configure(args.usetex)
    summary = {}
    if figures & {2, 4, 5, 6, 7}:
        imaging = imaging_records(data)
        side_views = imaging[~imaging["view"].str.contains("TV", na=False)]
        side_view_days = side_views[KEYS].drop_duplicates()
        summary["imaging_dates"] = int(imaging["Date"].nunique())
        summary["indexed_imaging_plant_days"] = len(imaging[KEYS].drop_duplicates())
    if figures & {4, 5, 6, 7}:
        dice = load_dice(data / "reconstructederror.txt")
    if figures & {4, 5}:
        raw, voxels = load_voxels(data, side_view_days, dice)
        summary["raw_voxel_plant_days"] = len(raw[KEYS].dropna().drop_duplicates())
        summary["retained_total_voxel_plant_days"] = len(voxels.dropna(subset=["total_voxels"])[KEYS].drop_duplicates())
        save_table(output, "retained_voxel_observations", voxels)
    if 7 in figures:
        skeleton = load_skeleton_traits(data, side_view_days, dice)

    if 2 in figures:
        heights = side_views.assign(height_cm=(5545 - side_views["highest_y"]) * 0.0427)
        heights = heights.groupby(KEYS + ["DAP"], as_index=False)["height_cm"].mean()
        leaf = pd.read_csv(data / "prednGIC20.prediction.csv", usecols=["fn", "lc"])
        leaf = leaf.join(session_keys(leaf["fn"])).merge(side_view_days, on=KEYS, validate="many_to_one")
        leaf = leaf.groupby(KEYS + ["DAP"], as_index=False)["lc"].max()
        save_table(output, "figure2a_height", heights)
        save_table(output, "figure2b_leaf_count", leaf)
        plots.trajectory(heights, "height_cm", "Height (cm)", output / "figure2a.svg")
        plots.trajectory(leaf, "lc", "Leaf Number", output / "figure2b.svg", sampling_days=(15, 32, 43))

    if 3 in figures:
        flowering, pairs = load_anthesis(data)
        save_table(output, "figure3a_anthesis", flowering)
        save_table(output, "figure3b_anthesis_pairs", pairs)
        plots.flowering_period(flowering, output / "figure3a.svg")
        summary["figure3b"] = plots.correlation(
            pairs, "DAP", "DaysToPollen", "Greenhouse Anthesis (DAP)", "Field Anthesis (DAP)",
            output / "figure3b.svg", identity_padding=(2, 2), figsize=(3.2, 3.2), background_alpha=0.7,
        )

    if 4 in figures:
        for panel, column, label in zip("abc", VOXEL_COLUMNS, ("Total Voxel", "Surface Voxel", "Projection")):
            plots.trajectory(voxels, column, label, output / f"figure4{panel}.svg", log=panel != "c")

    if 5 in figures:
        biomass, means = load_biomass(data)
        pairs = peak_biomass_pairs(voxels, biomass)
        save_table(output, "figure5a_biomass_means", means)
        save_table(output, "figure5bc_peak_voxel_pairs", pairs)
        plots.biomass_bars(means, output / "figure5a.svg")
        for panel, column, label in (
            ("b", "total_mass_g", "Weight: Total Plant (g)"),
            ("c", "stem_leaf_mass_g", "Weight: Stem and Leaf (g)"),
        ):
            summary[f"figure5{panel}"] = plots.correlation(
                pairs, "total_voxels", column, "Total Voxel", label, output / f"figure5{panel}.svg"
            )

    if 6 in figures:
        # Figure 6 was assembled before the image-side genotype labels were harmonized.
        figure6_skeleton = load_skeleton_traits(data, side_view_days, dice, harmonize_image_keys=False)
        save_table(output, "figure6_skeleton_observations", figure6_skeleton)
        angles = figure6_skeleton.dropna(subset=["mean_leaf_angle_deg"])
        internodes = angles.dropna(subset=["internode_distance_cm"])
        phyllotaxy = internodes.loc[internodes["DAP"].eq(PHYLLOTAXY_DAP)].dropna(subset=["phyllotaxy_deg"])
        save_table(output, "figure6c_phyllotaxy", phyllotaxy)
        plots.trajectory(angles, "mean_leaf_angle_deg", "Leaf Angle (degree)",
                         output / "figure6a.svg", last_dap=SKELETON_LAST_DAP)
        plots.trajectory(internodes, "internode_distance_cm", "Leaf Internode Distance (cm)",
                         output / "figure6b.svg", last_dap=SKELETON_LAST_DAP)
        plots.phyllotaxy_box(phyllotaxy, output / "figure6c.svg")

    if 7 in figures:
        daily, comparison = leaf_angle_correlations(data, skeleton)
        save_table(output, "figure7_skeleton_observations", skeleton)
        save_table(output, "figure7c_daily_correlations", daily)
        save_table(output, "figure7d_leaf_angle_pairs", comparison)
        eligible = daily.dropna(subset=["pearson_r"])
        plots.daily_box(eligible, output / "figure7c.svg")
        best = eligible.loc[eligible["pearson_r"].idxmax()]
        summary["figure7c"] = {"n_dates": len(eligible), "min_r": eligible["pearson_r"].min(),
                              "max_r": best["pearson_r"], "max_r_dap": int(best["DAP"])}
        summary["figure7d"] = plots.correlation(
            comparison, *ANGLE_PAIR, "Greenhouse Leaf Angle (degree)", "Field Leaf Angle (degree)",
            output / "figure7d.svg", identity_padding=(3, 0),
        )

    summary_text = json.dumps(summary, indent=2) + "\n"
    (output / "summary.json").write_text(summary_text, encoding="utf-8")
    print(summary_text, end="")


if __name__ == "__main__":
    main()
