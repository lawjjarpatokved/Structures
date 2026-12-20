m=1.0; mm=0.001*m; cm=0.01*m; km=1000.0*m; inch= 0.0254*m;ft=inch*12
KN=1.0; N=0.001*KN
Mpa= 10**3* KN/m**2; Gpa= 10**6* KN/m**2
sec=1
tonne=1*KN*(sec**2)/m; kg=0.001*tonne
lb = 4.4482216152605 * N   # 1 lbf = 4.4482216152605 N
kip = 1000.0 * lb
slug = lb * sec**2 / ft    # mass in US (F = m·a)
lbm = 0.45359237 * kg      # 1 lbm = 0.45359237 kg
psi = lb / inch**2
ksi = kip / inch**2
import matplotlib.pyplot as plt
import math
import matplotlib as mpl
import json
from pathlib import Path
import numpy as np
from libdenavit.interaction_diagram_2d import InteractionDiagram2d
import os
from helpers import get_Dmax_EoverD_LoverD,my_scatter_plot,compute_del2_over_del1
from matplotlib.lines import Line2D
from tqdm import tqdm
from scipy.interpolate import griddata
import pandas as pd
from libdenavit.section.database.aisc import wide_flange_database as wide_flange_database
import plotly.express as px
from Materials_config import Material_Info
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import itertools
from helpers import equally_spaced_thetas

SSRC_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "font.size": 8,
    "axes.labelsize": 9,
    "legend.fontsize": 7,
    "legend.title_fontsize": 7,
    "axes.linewidth": 0.8,
    "patch.linewidth": 0.8,        # edge of the info box and legend box
    "lines.linewidth": 1.5,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.edgecolor": "black",
    "legend.fancybox": False,
    "legend.framealpha": 1,
}

SSRC_STYLE_2 = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "font.size": 8,
    "axes.labelsize": 9,
    "legend.fontsize": 7,
    "legend.title_fontsize": 7,
    "axes.linewidth": 0.8,
    "patch.linewidth": 0.6,        # edge of the info box and legend box
    "lines.linewidth": 1,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.edgecolor": "black",
    "legend.fancybox": False,
    "legend.framealpha": 1,
}
SSRC_FIGURE_SIZE = (3.3, 2.6)  # inches; gives a plot area of about 2.6 x 2.0 in, as in the SSRC 2024 paper
SSRC_FIGURE_SIZE_LARGE = (6.0, 3.0)  # for a figure that takes a full row of the table

def plot_interaction_diagrams_for_section_colormap(json_file_path, frame_name, no_of_stories_list=None, bending_axes=None, colormap="viridis", use_original=True, save=True, show=True):

    matched_results = []

    for file_path in Path(json_file_path).glob("*.json"):

        with open(file_path) as f:
            content = json.load(f)

        data = content["data"]

        if data["column_section_name"] != frame_name or (no_of_stories_list is not None and data["no_of_stories"] not in no_of_stories_list) or (bending_axes is not None and data["bending_axes"] not in bending_axes):
            continue

        matched_results.append((data["storey_height"], content))

    if not matched_results:
        print("No matching files found.")
        return

    matched_results.sort(key=lambda x: x[0])

    heights = [height for height, content in matched_results]
    analyses = list(dict.fromkeys(key for height, content in matched_results for key in content if key != "data"))
    h_key, v_key = ("Original_ALR_H", "Original_ALR_V") if use_original else ("ALR_H", "ALR_V")

    n_cols = min(2, len(analyses))
    n_rows = math.ceil(len(analyses) / n_cols)

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(7*n_cols, 5*n_rows), sharex=True, sharey=True)
    axes = np.atleast_1d(axes).flatten()

    cmap = plt.get_cmap(colormap)
    norm = mpl.colors.Normalize(min(heights), max(heights) if max(heights) > min(heights) else min(heights) + 1)

    for ax, analysis in zip(axes, analyses):

        for height, content in matched_results:

            if analysis not in content:
                continue

            ALR_H, ALR_V = content[analysis][h_key], content[analysis][v_key]

            plt.sca(ax)
            InteractionDiagram2d(ALR_H, ALR_V).plot(color=cmap(norm(height)))

        ax.set(title=analysis, xlabel="ALR_H", ylabel="ALR_V", xlim=(0, None), ylim=(0, None))
        ax.grid()

    for ax in axes[len(analyses):]:
        ax.set_visible(False)

    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes.tolist(), label="Storey height (m)")
    fig.suptitle(f"{frame_name}, axis = {bending_axes}, stories = {no_of_stories_list}")

    if save:
        save_folder = Path("Column_Results/Check_Interaction_Diagrams") / frame_name
        save_folder.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_folder / f"{frame_name}_{bending_axes}_{no_of_stories_list}.png", dpi=300, bbox_inches="tight")

    if show:
        plt.show()

    plt.close(fig)

def plot_interaction_diagrams_for_all_analyses(json_file_path, use_original=True, save=True, show=False, analysis_types=None):
    plt.rcParams.update(SSRC_STYLE)
    h_key, v_key = ("Original_ALR_H", "Original_ALR_V") if use_original else ("ALR_H", "ALR_V")
    colors = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"]
    legend_names = {"GNA_Notional_Loads": "GNA_NL"}
    for file_path in tqdm(sorted(Path(json_file_path).glob("*.json")), desc="Plotting interaction diagrams", unit="file"):
        with open(file_path) as f:
            content = json.load(f)
        data = content["data"]
        frame_name = data["column_section"]["common_and_exceptions"]["common"][0]
        bending_axis = data["column_section"]["common_and_exceptions"]["common"][1]
        storey_height = data["storey_height"][0]
        no_of_stories = len(data["storey_height"])
        support_names = {"p": "Pinned", "f": "Fixed"}
        support = support_names[data["support"]]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        Leaning_column_load_ratio = round(Leaning_column_load_ratio, 2)
        Base_lateral_load=data["Base_Wind_load"]
        Base_vertical_load=data["D_floor_intensity"]
        Fy = Material_Info[data['Steel_Grade']]['Fy']
        Ag= wide_flange_database[frame_name]['A'] * inch**2
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        Z= wide_flange_database[frame_name]["Zx" if bending_axis == "x" else "Zy"] * inch**3
        Py = Fy * Ag
        Mp = Fy * Z
        slenderness_ratio = round(storey_height / r, 1)  # rounded to remove float noise
        plt.figure(figsize=SSRC_FIGURE_SIZE)
        i = 0
        for analysis, results in content.items():
            if analysis == "data" or (analysis_types is not None and analysis not in analysis_types):
                continue
            if not isinstance(results, dict) or results.get(h_key) is None or results.get(v_key) is None:
                continue
            curve_label = legend_names.get(analysis, analysis)
            # Normalized axes: first-order moment H*h over Mp, and axial load P over Py
            normalized_moment = [ALR_H * Base_lateral_load * storey_height / Mp for ALR_H in results[h_key]]
            normalized_axial_load = [ALR_V * Base_vertical_load / Py for ALR_V in results[v_key]]
            InteractionDiagram2d(normalized_moment, normalized_axial_load).plot(label=curve_label, color=colors[i % len(colors)], linestyle="-", marker="o", markersize=1.5)
            i += 1
        plt.xlabel(r"Lateral Load Ratio, $Hh/M_p$")
        plt.ylabel(r"Axial Load Ratio, $P/P_y$")
        plt.xlim(left=0)
        plt.ylim(bottom=0)
        plt.legend(loc="upper right")
        if save:
            folder = Path("Column_Results/Analysis_History") / str(data.get("Frame_id", file_path.stem))
            folder.mkdir(parents=True, exist_ok=True)
            # The file name also states every detail, so each figure stays identifiable outside its folder
            file_name = (f"{frame_name}_{bending_axis}_{no_of_stories}stories_{support}"
                         f"_lambda{Leaning_column_load_ratio}_Lr{slenderness_ratio:g}_interaction_diagrams")
            plt.savefig(folder / f"{file_name}.png", dpi=300, bbox_inches="tight")
            plt.savefig(folder / f"{file_name}.pdf", bbox_inches="tight")
            plt.savefig(folder / f"{file_name}.svg", bbox_inches="tight")
        if show:
            plt.show()
        plt.close()
 
def plot_interaction_diagram_comparison(json_file_path, cases, use_original=True, save=True, show=False,
                                        analysis_types=None, file_name=None):
    """Plot the interaction diagrams of several structural configurations ("cases") in one figure.

    Each case is a dict using any of these keys (values as in the filters of the other functions):
        frame_name, bending_axis, no_of_stories, support, slenderness_ratio, Leaning_column_load_ratio
    e.g. {"frame_name": "W14X730", "bending_axis": "x", "slenderness_ratio": 40, "Leaning_column_load_ratio": 0}
    Each case must match exactly one JSON file. Colors show the cases and line styles the analyses.
    The legend only lists the details that differ between the cases (and the analyses, if more than one)."""

    plt.rcParams.update(SSRC_STYLE_2)
    h_key, v_key = ("Original_ALR_H", "Original_ALR_V") if use_original else ("ALR_H", "ALR_V")
    colors = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"]
    line_styles = ["-", "--", ":", "-."]
    legend_names = {"GNA_Notional_Loads": "GNA_NL"}
    support_names = {"p": "Pinned", "f": "Fixed"}

    def describe(key, value, for_file_name=False):
        """Text for one detail of a case: for the legend, or shorter and plain for the file name."""
        if key == "bending_axis":
            return value if for_file_name else f"{value}-axis"
        if key == "no_of_stories":
            return f"{value}stories" if for_file_name else f"{value} {'story' if value == 1 else 'stories'}"
        if key == "support":
            return support_names[value]
        if key == "slenderness_ratio":
            return f"Lr{value:g}" if for_file_name else rf"$L/r$ = {value:g}"
        if key == "Leaning_column_load_ratio":
            return f"lambda{value:g}" if for_file_name else rf"$\lambda$ = {value:g}"
        return value  # frame_name

    # Details of every file in the folder, worked out the same way as in the other plotting functions
    files = []
    for file_path in tqdm(sorted(Path(json_file_path).glob("*.json")), desc="Searching for the cases", unit="file"):
        with open(file_path) as f:
            data = json.load(f)["data"]
        frame_name = data["column_section"]["common_and_exceptions"]["common"][0]
        bending_axis = data["column_section"]["common_and_exceptions"]["common"][1]
        storey_height = data["storey_height"][0]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        details = {"frame_name": frame_name,
                   "bending_axis": bending_axis,
                   "no_of_stories": len(data["storey_height"]),
                   "support": data["support"],
                   "slenderness_ratio": round(storey_height / r, 1),                      # rounded to remove float noise
                   "Leaning_column_load_ratio": round(Leaning_column_load_ratio, 2)}
        files.append((details, file_path))

    # The one file that matches each case
    matched = []
    for case in cases:
        matches = [(details, file_path) for details, file_path in files
                   if all(details[key] == value for key, value in case.items())]
        if len(matches) != 1:
            raise ValueError(f"Case {case} matches {len(matches)} files, but it must match exactly one. "
                             f"Check the values, or add keys (e.g. support) so that only one file fits.")
        matched.append(matches[0])

    # Details that differ between the cases go in the legend; details shared by all cases are left out
    keys = list(matched[0][0])
    differing_keys = [key for key in keys if len({details[key] for details, _ in matched}) > 1]
    common_keys = [key for key in keys if key not in differing_keys]

    plt.figure(figsize=SSRC_FIGURE_SIZE)
    analyses_plotted = []  # in the order they are first found; each analysis keeps one line style
    for case_number, (details, file_path) in enumerate(matched):
        with open(file_path) as f:
            content = json.load(f)
        for analysis, results in content.items():
            if analysis == "data" or (analysis_types is not None and analysis not in analysis_types):
                continue
            if not isinstance(results, dict) or results.get(h_key) is None or results.get(v_key) is None:
                continue
            if analysis not in analyses_plotted:
                analyses_plotted.append(analysis)
            line_style = line_styles[analyses_plotted.index(analysis) % len(line_styles)]
            InteractionDiagram2d(results[h_key], results[v_key]).plot(color=colors[case_number % len(colors)],
                                                                      linestyle=line_style, marker="o", markersize=0.4)

    plt.xlabel(r"Horizontal Load Ratio, $\mathrm{ALR}_{H}$")
    plt.ylabel(r"Vertical Load Ratio, $\mathrm{ALR}_{V}$")
    plt.xlim(left=0)
    plt.ylim(bottom=0)

    # Legend: one colored entry per case (what differs between them), one black entry per analysis (line style)
    handles = []
    if differing_keys:
        for case_number, (details, _) in enumerate(matched):
            label = ", ".join(describe(key, details[key]) for key in differing_keys)
            handles.append(plt.Line2D([], [], color=colors[case_number % len(colors)], label=label))
    if len(analyses_plotted) > 1:
        for style_number, analysis in enumerate(analyses_plotted):
            handles.append(plt.Line2D([], [], color="black", linestyle=line_styles[style_number % len(line_styles)],
                                      label=legend_names.get(analysis, analysis)))
    if handles:
        plt.legend(handles=handles, loc="upper right")

    if save:
        folder = Path("Column_Results/interaction_diagram_comparisons")
        folder.mkdir(parents=True, exist_ok=True)
        if file_name is None:
            # Shared details once, then the differing details of each case joined by "_vs_"
            parts = [describe(key, matched[0][0][key], for_file_name=True) for key in common_keys]
            if differing_keys:
                parts.append("_vs_".join("_".join(describe(key, details[key], for_file_name=True) for key in differing_keys)
                                         for details, _ in matched))
            file_name = "_".join(parts + ["interaction_diagrams"])
        plt.savefig(folder / f"{file_name}.png", dpi=300, bbox_inches="tight")
        plt.savefig(folder / f"{file_name}.pdf", bbox_inches="tight")
        plt.savefig(folder / f"{file_name}.svg", bbox_inches="tight")
    if show:
        plt.show()
    plt.close()

def plot_interaction_diagrams_for_all_analyses_with_exit_messages(json_file_path, use_original=True, save=True, show=False, analysis_types=None):
    plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "font.size": 10})
    h_key, v_key = ("Original_ALR_H", "Original_ALR_V") if use_original else ("ALR_H", "ALR_V")
    line_colors = ["#24609c", "#76c9e8", "#178a35", "#c7b23b", "#e85b79", "#a52b78"]
    line_styles = ["-", "--", "-.", ":", "-", "--"]
    legend_names = {"GNA_Notional_Loads": "GNA_NL"}
    marker_types = {"Strain Limit": "o", "Eigenvalue Limit": "s", "P-M Interaction Limit": "^"}
    marker_colors = {"Strain Limit": "black", "Eigenvalue Limit": "red", "P-M Interaction Limit": "purple"}
    for file_path in Path(json_file_path).glob("*.json"):
        with open(file_path) as f:
            content = json.load(f)
        data = content["data"]
        frame_name = data["column_section"]["common_and_exceptions"]["common"][0]
        bending_axis = data["column_section"]["common_and_exceptions"]["common"][1]
        storey_height = data["storey_height"][0]
        no_of_stories = len(data["storey_height"])
        support_names = {"p": "Pinned", "f": "Fixed"}
        support = support_names[data["support"]]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = storey_height / r
        fig, ax = plt.subplots(figsize=(6, 4.5))
        curve_handles = []
        exit_labels_found = []
        for analysis, results in content.items():
            if analysis == "data" or (analysis_types is not None and analysis not in analysis_types):
                continue
            if not isinstance(results, dict) or results.get(h_key) is None or results.get(v_key) is None:
                continue
            i = len(curve_handles)
            ALR_H, ALR_V = results[h_key], results[v_key]
            curve_label = legend_names.get(analysis, analysis)
            line, = ax.plot(ALR_H, ALR_V, label=curve_label, color=line_colors[i % len(line_colors)], linestyle=line_styles[i % len(line_styles)], linewidth=1.8)
            curve_handles.append(line)
            exit_messages = results.get("exit_message", [])
            if isinstance(exit_messages, str):
                exit_messages = [None] * (len(ALR_H) - 1) + [exit_messages]
            for x, y, message in zip(ALR_H, ALR_V, exit_messages):
                if not message:
                    continue
                if "Strain" in message:
                    label = "Strain Limit"
                elif "Eigenvalue" in message:
                    label = "Eigenvalue Limit"
                elif "P_M_M" in message or "Interaction" in message:
                    label = "P-M Interaction Limit"
                else:
                    continue
                if label not in exit_labels_found:
                    exit_labels_found.append(label)
                ax.scatter(x, y, color=marker_colors[label], marker=marker_types[label], s=7, zorder=3)
        ax.set_xlabel(r"Horizontal Load Ratio, $\mathrm{ALR}_{H}$")
        ax.set_ylabel(r"Vertical Load Ratio, $\mathrm{ALR}_{V}$")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.tick_params(direction="in", top=True, right=True)
        info_lines = [
            f"Section: {frame_name}",
            f"Bending axis: {bending_axis}",
            f"Stories: {no_of_stories}",
            f"Support: {support}",
            rf"$L/r = {slenderness_ratio:.1f}$",
            rf"$\lambda = {Leaning_column_load_ratio:.2f}$",
        ]
        info = "\n".join(info_lines)
        legend1 = ax.legend(handles=curve_handles, title=info, loc="upper right", fontsize=9, title_fontsize=9,
                            alignment="left", fancybox=False, edgecolor="black", framealpha=1)
        ax.add_artist(legend1)
        if exit_labels_found:
            marker_handles = [plt.Line2D([], [], color=marker_colors[label], marker=marker_types[label], linestyle="None", markersize=4, label=label) for label in exit_labels_found]
            ax.legend(handles=marker_handles, loc="lower left", frameon=False, fontsize=8, title_fontsize=9)
        if save:
            folder = Path("Column_Results/Analysis_History") / str(data.get("Frame_id", file_path.stem))
            folder.mkdir(parents=True, exist_ok=True)
            fig.savefig(folder / "interaction_diagrams_with_exit_messages.png", dpi=300, bbox_inches="tight")
            fig.savefig(folder / "interaction_diagrams_with_exit_messages.svg", bbox_inches="tight")
        if show:
            plt.show()
        plt.close(fig)

def structural_parameter_vs_radial_error_multiple_temp(json_file_path, analysis_types, PARAMETER='slenderness_ratio', plot_interaction_diagram=False,
                                      frame_names_list=None,
                                      slenderness_ratios_list=None,
                                      no_of_stories_list=None,
                                      bending_axes_list=None,
                                      support_list=None,
                                      leaning_column_load_ratio_list=None, show=False, show_safe_region=False,
                                      figure_size=SSRC_FIGURE_SIZE):

    if len(analysis_types) < 2:
        raise ValueError(f"At least two analysis types must be provided, got {analysis_types}")

    analysis1 = analysis_types[0]

    save_folder=os.path.join("Column_Results",f"parametric_{PARAMETER} vs min_radial_error")
    results_data = []
    found_cases = []  # every case found in the folder that matches the filters
    problems = []     # every requested case or result that was not found
    theta_list = np.linspace(0, 90, 1000)

    Folder=Path(json_file_path)
    for file_path in tqdm(sorted(Folder.glob("*.json")), desc="Processing Frames", unit="frame"):
        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)
        data = content['data']

        #### Read structural parameters from json file ###
        frame_id = data['Frame_id']
        frame_name = data['column_section']['common_and_exceptions']['common'][0]  ### !!!! This works only for MFColumn Results
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]### !!!! This works only for MFColumn Results
        storey_height = data["storey_height"][0]
        no_of_stories = len(data["storey_height"])
        support = data["support"]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]

        ##### Get section properties from aisc database ####
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = storey_height / r

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (slenderness_ratios_list is None or round(slenderness_ratio, 1) in slenderness_ratios_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        and (leaning_column_load_ratio_list is None or round(Leaning_column_load_ratio, 2) in leaning_column_load_ratio_list)
                        )

        if not matches_filter:
            continue

        found_cases.append({'section': frame_name, 'stories': no_of_stories, 'axis': bending_axis, 'support': support,
                            'slenderness': round(slenderness_ratio, 1), 'lambda': round(Leaning_column_load_ratio, 2)})
        case_name = (f"{frame_name}, {no_of_stories} stories, {bending_axis}-axis, support {support}, "
                     f"L/r = {slenderness_ratio:.1f}, lambda = {Leaning_column_load_ratio:g} ({file_path.name})")

        #### Check that every analysis has results in this file ####
        missing_analyses = [analysis for analysis in analysis_types
                            if analysis not in content or not content[analysis].get('Original_ALR_H')]
        if missing_analyses:
            problems.append(f"No {', '.join(missing_analyses)} results for {case_name}")
            continue

        if PARAMETER.lower()=='slenderness_ratio':
            parameter = slenderness_ratio

        # Interaction diagram of the reference analysis
        analysis1_interaction_diagram = InteractionDiagram2d(content[analysis1]['Original_ALR_H'],
                                                             content[analysis1]['Original_ALR_V'])

        #####################################################################
        # Compare analysis1 with every other analysis provided
        #####################################################################

        for analysis2 in analysis_types[1:]:

            analysis2_interaction_diagram = InteractionDiagram2d(content[analysis2]['Original_ALR_H'],
                                                                 content[analysis2]['Original_ALR_V'])

            errors = analysis1_interaction_diagram.compare_two(analysis2_interaction_diagram, theta_list, degrees=True)

            max_positive_error=np.max(errors)
            min_negative_error=np.min(errors)
            theta_max_error = theta_list[np.argmax(errors)]
            theta_min_error = theta_list[np.argmin(errors)]
            if np.isnan(min_negative_error):
                problems.append(f"Radial error of {analysis1} vs {analysis2} could not be computed for {case_name}")

            if plot_interaction_diagram:

                d_min=analysis2_interaction_diagram.radial_distance(theta_min_error, degrees=True)
                d_max=analysis1_interaction_diagram.radial_distance(theta_max_error,degrees=True)

                plt.figure(figsize=(7, 6))

                analysis1_interaction_diagram.plot('-r', label=analysis1)
                analysis2_interaction_diagram.plot('-b', label=analysis2)

                x_min=[0,d_min*np.cos(np.radians(theta_min_error))]
                y_min=[0,d_min*np.sin(np.radians(theta_min_error))]

                x_max=[0,d_max*np.cos(np.radians(theta_max_error))]
                y_max=[0,d_max*np.sin(np.radians(theta_max_error))]

                plt.plot(x_min, y_min, color='green', linestyle='--', linewidth=2, label=f'Max Unconservative Error ({min_negative_error:.4f})')

                plt.plot(x_max, y_max, color='magenta', linestyle='-.', linewidth=2, label=f'Max Conservative Error ({max_positive_error:.4f})')

                plt.legend()
                plt.title(f'Interaction Diagram for Frame {frame_id}')
                plt.xlabel('ALR_H')
                plt.ylabel('ALR_V')
                plt.grid()
                interaction_diagram_save_path=os.path.join("Column_Results/Analysis_History", f"{frame_id}")
                os.makedirs(interaction_diagram_save_path, exist_ok=True)
                plt.savefig(os.path.join(interaction_diagram_save_path, f'interaction_diagram_{frame_id}_{analysis1}_vs_{analysis2}.png'))
                plt.close()

            # Store data as dictionary for DataFrame
            results_data.append({
                'frame': frame_id,
                'section': frame_name,
                'axis': bending_axis,
                'stories': no_of_stories,
                'height': storey_height,
                'support': support,
                'Leaning_column_load_ratio': Leaning_column_load_ratio,
                'radius_of_gyration': r,
                PARAMETER: parameter,
                'comparison': f'{analysis1} vs {analysis2}',
                'max_positive_error': max_positive_error,
                'min_negative_error':min_negative_error
            })

    #### Stop if any requested case or result was not found ####
    # Every combination of the lists that were given must have a json file
    requested = {'section': frame_names_list, 'stories': no_of_stories_list, 'axis': bending_axes_list,
                 'support': support_list, 'slenderness': slenderness_ratios_list, 'lambda': leaning_column_load_ratio_list}
    given = {name: values for name, values in requested.items() if values is not None}
    found = {tuple(case[name] for name in given) for case in found_cases}
    for combination in itertools.product(*given.values()):
        if combination not in found:
            problems.append("No json file for " + ", ".join(f"{name} = {value}" for name, value in zip(given, combination)))

    if problems:
        raise ValueError(f"{len(problems)} requested results were not found:\n" + "\n".join(problems))
    if not results_data:
        raise ValueError("No json files match the selected filters")

    #####################################################################
    # Plots in the SSRC paper style (same look as the other paper figures)
    #####################################################################

    plt.rcParams.update(SSRC_STYLE)
    colors = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"]
    legend_names = {"GNA_Notional_Loads": "GNA_NL"}

    # Points of each comparison: {analysis2: (slenderness ratios, minimum errors in %)}
    points = {}
    for analysis2 in analysis_types[1:]:
        rows = [row for row in results_data if row['comparison'] == f'{analysis1} vs {analysis2}']
        points[analysis2] = ([row[PARAMETER] for row in rows], [row['min_negative_error'] * 100 for row in rows])

    # File name based on the selected filters, e.g. W21X62_axis_x_stories_1_support_p_LCLR_0
    section_name = "All_sections"
    if frame_names_list is not None:
        section_name = f"{len(frame_names_list)}sections"
        if len(frame_names_list) == 1:
            section_name = frame_names_list[0]
    axis_text = "All"
    if bending_axes_list is not None:
        axis_text = ", ".join(bending_axes_list)
    stories_text = "All"
    if no_of_stories_list is not None:
        stories_text = ", ".join(str(n) for n in no_of_stories_list)
    support_text = "All"
    if support_list is not None:
        support_text = ", ".join(support_list)
    lambda_text = "All"
    if leaning_column_load_ratio_list is not None:
        lambda_text = ", ".join(str(v) for v in leaning_column_load_ratio_list)
    base_filename = (f"{section_name}_axis_{axis_text}_stories_{stories_text}_support_{support_text}"
                     f"_LCLR_{lambda_text}").replace(", ", "+")
    os.makedirs(save_folder, exist_ok=True)

    def finish_and_save(suffix=""):
        """Zero line, -5% line, safe region (optional), labels and legend, then save (suffix: end of the file name)."""
        plt.axhline(0, color='black', linewidth=1)
        plt.axhline(-5, color='black', linestyle=':', linewidth=1)  # -5 % line, not in the legend
        if show_safe_region:
            y_bottom, y_top = plt.ylim()
            plt.axhspan(-5, y_top, color='green', alpha=0.15, zorder=0, label=r'Safe region ($\varepsilon$ > -5%)')
            plt.ylim(y_bottom, y_top)
        plt.xlabel(r'Slenderness Ratio, $L/r$')
        plt.gca().xaxis.set_major_locator(MultipleLocator(10))  # x labels at 10, 20, 30, ...
        plt.ylabel(r'Minimum Radial Error, $\varepsilon$ (%)')
        plt.grid(True, alpha=0.3)
        plt.legend(loc="best")
        for extension in ["png", "pdf", "svg"]:
            plt.savefig(os.path.join(save_folder, f"{base_filename}{suffix}.{extension}"), dpi=300, bbox_inches="tight")
        if show:
            plt.show()
        plt.close()

    #### Box plot of the spread over the sections, boxes of the comparisons side by side ####
    # Rounded so that sections at the same slenderness fall in the same box (removes float noise)
    all_slenderness = sorted({round(v, 1) for x, y in points.values() for v in x})
    gap = min(np.diff(all_slenderness)) if len(all_slenderness) > 1 else 10  # smallest step between slenderness values
    box_width = 0.8 * gap / len(points)

    plt.figure(figsize=figure_size)  # SSRC_FIGURE_SIZE_LARGE by default, or SSRC_FIGURE_SIZE
    for i, (analysis2, (x, y)) in enumerate(points.items()):
        x_rounded = [round(v, 1) for v in x]
        groups = sorted(set(x_rounded))
        errors_per_group = [[error for xr, error in zip(x_rounded, y) if xr == group] for group in groups]
        offset = (i - (len(points) - 1) / 2) * box_width  # shift each comparison's boxes sideways
        plt.boxplot(errors_per_group, positions=[group + offset for group in groups], widths=0.9 * box_width,
                    patch_artist=True, manage_ticks=False,
                    boxprops=dict(facecolor=colors[i % len(colors)], edgecolor='black', linewidth=0.6),
                    medianprops=dict(color='black', linewidth=0.8), whiskerprops=dict(linewidth=0.6),
                    capprops=dict(linewidth=0.6), flierprops=dict(marker='o', markersize=2))
        plt.plot([], [], 's', color=colors[i % len(colors)], markeredgecolor='black', markeredgewidth=0.6,
                 label=rf'$\varepsilon$({legend_names.get(analysis2, analysis2)})')  # legend entry for the boxes
    finish_and_save()

    #### Scatter plot in the SSRC style: the points of each case joined by a line ####
    # One case = same section, axis, support, stories and λ. Color = analysis (as in the box plot), line style = case
    lines = {}  # {(comparison, section, axis, support, stories, λ): [(slenderness ratio, minimum error in %), ...]}
    for row in results_data:
        key = (row['comparison'], row['section'], row['axis'], row['support'], row['stories'],
               round(row['Leaning_column_load_ratio'], 2))
        lines.setdefault(key, []).append((row[PARAMETER], row['min_negative_error'] * 100))
    cases = sorted({key[1:] for key in lines})  # the cases, without the comparison

    line_styles = ['-', '--', '-.', (0, (5, 1, 1, 1, 1, 1))]  # no dotted style, which is used for the -5 % line
    markers = ['o', 's', '^', 'D', 'v']
    plt.figure(figsize=figure_size)
    for case_number, case in enumerate(cases):
        for i, analysis2 in enumerate(analysis_types[1:]):
            x, y = zip(*sorted(lines[(f'{analysis1} vs {analysis2}',) + case]))  # points in order of slenderness
            plt.plot(x, y, color=colors[i % len(colors)], linestyle=line_styles[case_number % len(line_styles)],
                     marker=markers[case_number % len(markers)], markersize=3, markeredgecolor='black', markeredgewidth=0.4)

    # Legend: one colored entry per analysis, one black entry per case
    # (stories and λ are always shown; section, axis and support only when they differ between the cases)
    for i, analysis2 in enumerate(analysis_types[1:]):
        plt.plot([], [], color=colors[i % len(colors)], label=rf'$\varepsilon$({legend_names.get(analysis2, analysis2)})')
    extra_keys = [key for key in ['section', 'axis', 'support'] if len({row[key] for row in results_data}) > 1]
    for case_number, (section, axis, support, stories, lclr) in enumerate(cases):
        case_details = {'section': section, 'axis': axis, 'support': support}
        label_parts = [f"{key} {case_details[key]}" for key in extra_keys]
        label_parts += [f"{stories} {'story' if stories == 1 else 'stories'}", f"LCLR {lclr:g}"]
        plt.plot([], [], color='black', linestyle=line_styles[case_number % len(line_styles)],
                 marker=markers[case_number % len(markers)], markersize=3, label=", ".join(label_parts))
    finish_and_save("_scatter")

    #####################################################################
    # Interactive scatter plot with hover data, saved as HTML only (the paper version is the SSRC scatter above)
    #####################################################################

    # Create DataFrame from results
    results_df = pd.DataFrame(results_data)

    # Define hover data with formatting
    hover_data_config = {
        'section': True,
        'axis': True,
        'stories': True,
        'height': ':.3f',
        'support': True,
        'Leaning_column_load_ratio': ':.2f',
        'radius_of_gyration': ':.3f',
        f'{PARAMETER}': ':.3f',
        'comparison': True,
        'max_positive_error': ':.6f',
        'min_negative_error':':.6f'
    }

    # One scatter plot for each comparison, combined in one figure
    fig = None
    for i, analysis2 in enumerate(analysis_types[1:]):

        comparison_name = f'{analysis1} vs {analysis2}'

        comparison_df = results_df[
            results_df['comparison'] == comparison_name
        ]

        temp_fig = my_scatter_plot(
            comparison_df,
            x_col=f'{PARAMETER}',
            y_col='min_negative_error',
            hover_data=hover_data_config,
            xlabel=f'{PARAMETER}',
            ylabel='Minimum Radial Error',
            title=f'{PARAMETER} vs Radial Error ({analysis1} > Other Analyses)'
        )

        # Give this comparison its own color (the same as its boxes) and legend name
        for trace in temp_fig.data:
            trace.name = f"ε({legend_names.get(analysis2, analysis2)})"
            trace.showlegend = True
            trace.marker.color = colors[i % len(colors)]

        # First comparison becomes the main figure
        if fig is None:
            fig = temp_fig

        # Add subsequent comparisons to the same figure
        else:
            for trace in temp_fig.data:
                fig.add_trace(trace)

    html_path = os.path.join(save_folder, f"{base_filename}_scatter.html")
    fig.write_html(html_path)
    print(f"Interactive plot saved to: {html_path}")
    if show:
        fig.show()

    return results_data

def structural_parameter_vs_radial_error_at_theta(json_file_path, analysis_types, theta_values_deg, PARAMETER='slenderness_ratio',
                                                  frame_names_list=None,
                                                  slenderness_ratios_list=None,
                                                  no_of_stories_list=None,
                                                  bending_axes_list=None,
                                                  support_list=None,
                                                  leaning_column_load_ratio_list=None):
    """Like structural_parameter_vs_radial_error_multiple_temp, but instead of the minimum error over all theta it
    plots the error at each chosen theta, i.e. a cross-section of the theta vs error curves.
    theta_values_deg: list of angles in degrees, e.g. [60, 85, 89]. Each angle gets its own scatter plot and box plot."""

    if len(analysis_types) < 2:
        raise ValueError(f"At least two analysis types must be provided, got {analysis_types}")

    analysis1 = analysis_types[0]
    theta_values_deg = list(theta_values_deg)

    save_folder = os.path.join("Column_Results", f"parametric{PARAMETER} vs radial error at theta")
    results_data = []

    Folder = Path(json_file_path)
    for file_path in tqdm(sorted(Folder.glob("*.json")), desc="Processing Frames", unit="frame"):
        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)
        data = content['data']

        #### Read structural parameters from json file ###
        frame_id = data['Frame_id']
        frame_name = data['column_section']['common_and_exceptions']['common'][0]  ### !!!! This works only for MFColumn Results
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]### !!!! This works only for MFColumn Results
        storey_height = data["storey_height"][0]
        no_of_stories = len(data["storey_height"])
        support = data["support"]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]

        ##### Get section properties from aisc database ####
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = storey_height / r

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (slenderness_ratios_list is None or round(slenderness_ratio, 1) in slenderness_ratios_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        and (leaning_column_load_ratio_list is None or round(Leaning_column_load_ratio, 2) in leaning_column_load_ratio_list)
                        )

        if not matches_filter:
            continue

        if PARAMETER.lower()=='slenderness_ratio':
            parameter = slenderness_ratio

        # Interaction diagram of the reference analysis
        analysis1_interaction_diagram = InteractionDiagram2d(content[analysis1]['Original_ALR_H'],
                                                             content[analysis1]['Original_ALR_V'])

        #####################################################################
        # Compare analysis1 with every other analysis, at the chosen theta values only
        #####################################################################

        for analysis2 in analysis_types[1:]:

            analysis2_interaction_diagram = InteractionDiagram2d(content[analysis2]['Original_ALR_H'],
                                                                 content[analysis2]['Original_ALR_V'])

            errors = analysis1_interaction_diagram.compare_two(analysis2_interaction_diagram, theta_values_deg, degrees=True)

            # Store one row per theta value
            for theta_deg, error in zip(theta_values_deg, errors):
                results_data.append({
                    'frame': frame_id,
                    'section': frame_name,
                    'axis': bending_axis,
                    'stories': no_of_stories,
                    'height': storey_height,
                    'support': support,
                    'radius_of_gyration': r,
                    PARAMETER: parameter,
                    'comparison': f'{analysis1} vs {analysis2}',
                    'theta_deg': theta_deg,
                    'error': error
                })

    if not results_data:
        raise ValueError(f"No files in '{json_file_path}' match the selected filters. Check the filter lists "
                         f"(slenderness ratios are rounded to 1 decimal, λ to 2 decimals).")

    # Create DataFrame from results (one row per frame, comparison and theta)
    results_df = pd.DataFrame(results_data)

    # Define hover data with formatting
    hover_data_config = {
        'section': True,
        'axis': True,
        'stories': True,
        'height': ':.3f',
        'support': True,
        'radius_of_gyration': ':.3f',
        PARAMETER: ':.3f',
        'error': ':.6f'
    }

    axis_style = dict(showgrid=True, gridcolor="rgba(0,0,0,0.12)", gridwidth=1,
                      showline=True, linewidth=1.3, linecolor="black", mirror=True,
                      ticks="outside", ticklen=5, tickwidth=1, tickcolor="black",
                      zeroline=True, zerolinecolor="black", zerolinewidth=2.2)

    #### Info box and file name based on the selected filters ####
    support_names = {"p": "Pinned", "f": "Fixed"}
    section_text = "All"
    section_name = "All"
    if frame_names_list is not None:
        # Info box: 3 sections per line. File name: the section, or the number of sections
        section_lines = [", ".join(frame_names_list[i:i + 3]) for i in range(0, len(frame_names_list), 3)]
        section_text = "<br>".join(section_lines)
        section_name = f"{len(frame_names_list)}sections"
        if len(frame_names_list) == 1:
            section_name = frame_names_list[0]
    axis_text = "All"
    if bending_axes_list is not None:
        axis_text = ", ".join(bending_axes_list)
    support_text = "All"
    if support_list is not None:
        support_text = ", ".join(support_names[s] for s in support_list)
    lambda_text = "All"
    if leaning_column_load_ratio_list is not None:
        lambda_text = ", ".join(str(v) for v in leaning_column_load_ratio_list)

    info_lines = [
        f"Section: {section_text}",
        f"Bending axis: {axis_text}",
        f"Support: {support_text}",
        f"λ = {lambda_text}",
    ]
    os.makedirs(save_folder, exist_ok=True)
    filter_text = f"{section_name}_{axis_text}_{support_text}_lambda{lambda_text}".replace(", ", "+")

    #####################################################################
    # One scatter plot and one box plot for each theta value
    #####################################################################

    for theta_deg in theta_values_deg:

        theta_df = results_df[results_df['theta_deg'] == theta_deg]
        title = f'{PARAMETER} vs Radial Error at θ = {theta_deg:g}° ({analysis1} > Other Analyses)'
        error_label = f'Radial Error at θ = {theta_deg:g}°'

        # Plot 1: scatter plot with one color per comparison
        fig = px.scatter(theta_df,
                         x=PARAMETER,
                         y='error',
                         color='comparison',
                         hover_data=hover_data_config,
                         labels={'error': error_label},
                         title=title)

        fig.update_traces(marker=dict(size=6, opacity=0.9, line=dict(color="black", width=0.7)))

        # Plot 2: box plot of the spread over the sections
        # Rounded so that sections at the same slenderness fall in the same box (removes float noise)
        fig_box = px.box(theta_df,
                         x=theta_df[PARAMETER].round(1),
                         y='error',
                         color='comparison',
                         labels={'x': PARAMETER, 'error': error_label},
                         title=title)

        fig_box.update_layout(boxmode="group")

        # Same style, info box and saving for both plots
        base_filename = f"{PARAMETER}_vs_radial_error_theta{theta_deg:g}_{analysis1}_vs_{'_'.join(analysis_types[1:])}_{filter_text}"

        figures = {"": fig, "_box": fig_box}  # file name ending for each plot
        for suffix, figure in figures.items():
            figure.update_layout(xaxis=axis_style, yaxis=axis_style,
                                 width=800, height=550,
                                 plot_bgcolor="white", paper_bgcolor="white",
                                 font=dict(family="Arial", size=15, color="black"),
                                 title=dict(x=0.5, xanchor="center"),
                                 margin=dict(l=75, r=20, t=60, b=65),
                                 legend_title_text="")
            figure.add_annotation(text="<br>".join(info_lines + [f"θ = {theta_deg:g}°"]), xref="paper", yref="paper",
                                  x=0.98, y=0.02, xanchor="right", yanchor="bottom", align="left", showarrow=False,
                                  bgcolor="white", bordercolor="black", borderwidth=1, borderpad=4)

            # Save as interactive HTML
            html_path = os.path.join(save_folder, f"{base_filename}{suffix}.html")
            figure.write_html(html_path)
            print(f"Interactive plot saved to: {html_path}")

            png_path = os.path.join(save_folder, f"{base_filename}{suffix}.png")
            figure.write_image(png_path, width=1000, height=600)
            print(f"Static PNG image saved to: {png_path}")
            figure.show()

    return results_df


def plot_error_heatmap(x_values, errors_by_slenderness, save_path, xlabel=r'$\theta$ (degrees)', show=False):
    """Error-range bars: one horizontal bar per slenderness ratio, colored by error range along the x-axis.
    x_values must be evenly spaced (theta, or the common Δ2/Δ1 grid). Missing values (NaN) are left empty,
    so each bar only covers the x-range where that frame has data."""

    slenderness_values = sorted(errors_by_slenderness)
    error_matrix = np.array([errors_by_slenderness[s] for s in slenderness_values]) * 100
    category_colors = ['#d6604d', '#f4a582', '#5aae61']  # error < -5 %, between -5 % and 0 %, error >= 0 %
    category_labels = [r'$\varepsilon$ < -5% (unconservative, unsafe)', r'-5% ≤ $\varepsilon$ < 0% (unconservative, safe)',
                       r'$\varepsilon$ ≥ 0% (conservative)']
    category_bounds = [-np.inf, -5, 0, np.inf]
    category_norm = BoundaryNorm(category_bounds, ncolors=3)

    # Cell edges along x, half a step on either side of each x value
    dx = x_values[1] - x_values[0]
    x_edges = np.append(x_values - dx / 2, x_values[-1] + dx / 2)

    plt.figure(figsize=SSRC_FIGURE_SIZE)
    for row in range(len(slenderness_values)):  # one bar per slenderness ratio, with a gap between bars
        plt.pcolormesh(x_edges, [row - 0.35, row + 0.35], error_matrix[row:row + 1],
                       cmap=ListedColormap(category_colors), norm=category_norm)
    plt.yticks(range(len(slenderness_values)), [f"{s:g}" for s in slenderness_values])
    plt.ylim(-0.6, len(slenderness_values) - 0.4)
    plt.xlabel(xlabel)
    plt.ylabel(r'$L/r$')
    plt.grid(True, axis='x', color='black', alpha=0.25, linewidth=0.6)

    # Legend under the plot, listing only the error ranges that appear in this figure
    category_patches = []
    for k in range(3):
        if ((error_matrix >= category_bounds[k]) & (error_matrix < category_bounds[k + 1])).any():
            category_patches.append(Patch(facecolor=category_colors[k], edgecolor='black', linewidth=0.5,
                                          label=category_labels[k]))
    plt.legend(handles=category_patches, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=min(2, len(category_patches)),
               frameon=False, handlelength=1.2, columnspacing=1.0)

    if save_path is not None:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    if show:
        plt.show()
    else:
        plt.close()

def plot_normalized_axial_load_vs_error_by_slenderness(json_file_path, test_analysis, benchmark_analysis='GMNIA',
                                       frame_names_list=None,
                                       slenderness_ratios_list=None,
                                       no_of_stories_list=None,
                                       bending_axes_list=None,
                                       support_list=None,
                                       leaning_column_load_ratio_list=None,
                                       no_of_points=101, show_safe_region=True):
    """Radial error against the normalized axial load P/Py, and against the normalized lateral load Hh/Mp,
    one curve per slenderness ratio. Each point is on a ray from the origin; its P/Py and Hh/Mp are where that ray
    meets the test interaction diagram. The rays are chosen so that the points are equally spaced in P/Py."""

    plt.rcParams.update(SSRC_STYLE)
    support_names = {"p": "Pinned", "f": "Fixed"}
    save_folder = os.path.join("Column_Results", "P_over_Py_vs_error_by_slenderness")

    # One plot for each (section, bending axis, stories, support, λ); inside it, P/Py, Hh/Mp and errors for each slenderness ratio
    curves = {}

    Folder = Path(json_file_path)
    for file_path in tqdm(sorted(Folder.glob("*.json")), desc="Processing Frames", unit="frame"):

        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)
        data = content['data']

        #### Read structural parameters from json file ###
        frame_name = data['column_section']['common_and_exceptions']['common'][0]
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]
        storey_height = data["storey_height"][0]
        no_of_stories = len(data["storey_height"])
        support = data["support"]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        Leaning_column_load_ratio = round(Leaning_column_load_ratio, 2)

        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = round(storey_height / r, 1)  # rounded to remove float noise

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (slenderness_ratios_list is None or slenderness_ratio in slenderness_ratios_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        and (leaning_column_load_ratio_list is None or Leaning_column_load_ratio in leaning_column_load_ratio_list)
                        )

        if not matches_filter:
            continue

        # Radial error of the test analysis with respect to the benchmark
        benchmark_interaction_diagram = InteractionDiagram2d(content[benchmark_analysis]['Original_ALR_H'],
                                                             content[benchmark_analysis]['Original_ALR_V'])
        test_interaction_diagram = InteractionDiagram2d(content[test_analysis]['Original_ALR_H'],
                                                        content[test_analysis]['Original_ALR_V'])

        # Rays through points equally spaced in ALR_V on the test diagram, and the radial error along each ray
        theta_list = equally_spaced_thetas(test_interaction_diagram, no_of_points)
        errors = np.array(benchmark_interaction_diagram.compare_two(test_interaction_diagram, theta_list, degrees=True), dtype=float)

        # P/Py of those points: the same ALR_V values that equally_spaced_thetas used, times the floor load, over Py
        Fy = Material_Info[data['Steel_Grade']]['Fy']
        Py = Fy * wide_flange_database[frame_name]['A'] * inch**2
        P_over_Py = np.linspace(0, max(test_interaction_diagram.idy), no_of_points) * data["D_floor_intensity"] / Py

        # Hh/Mp of the same points: their ALR_H (radial distance times cos theta) times the lateral load and the story height, over Mp
        Mp = Fy * wide_flange_database[frame_name]["Zx" if bending_axis == "x" else "Zy"] * inch**3
        test_ALR_H = np.array(test_interaction_diagram.radial_distance(theta_list, degrees=True), dtype=float) * np.cos(np.radians(theta_list))
        Hh_over_Mp = test_ALR_H * data["Base_Wind_load"] * storey_height / Mp

        key = (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio)
        if key not in curves:
            curves[key] = {}
        curves[key][slenderness_ratio] = {'P_over_Py': P_over_Py, 'Hh_over_Mp': Hh_over_Mp, 'errors': errors}

    if not curves:
        raise ValueError(f"No files in '{json_file_path}' match the selected filters. Check the filter lists "
                         f"(slenderness ratios are rounded to 1 decimal, λ to 2 decimals).")

    # Each frame reaches its own largest P/Py, so for the heat maps the errors are interpolated onto one common
    # P/Py grid. Cells beyond a frame's own P/Py range stay empty (NaN).
    largest_P_over_Py = max(points['P_over_Py'].max() for errors_by_slenderness in curves.values()
                            for points in errors_by_slenderness.values())
    P_grid = np.linspace(0, largest_P_over_Py, no_of_points)

    def on_grid(P_over_Py, errors):
        return np.interp(P_grid, P_over_Py, errors, left=np.nan, right=np.nan)

    def plot_errors_against(errors_by_slenderness, x_name, xlabel, save_path):
        """One curve per slenderness ratio: radial error against P/Py or Hh/Mp (x_name), with the -5 % line,
        the safe region (if wanted) and an L/r colorbar, then save."""
        slenderness_values = sorted(errors_by_slenderness)
        colors = plt.cm.viridis(np.linspace(0, 0.9, len(slenderness_values)))  # dark = stocky, light = slender

        plt.figure(figsize=SSRC_FIGURE_SIZE)

        for slenderness_ratio, color in zip(slenderness_values, colors):
            points = errors_by_slenderness[slenderness_ratio]
            plt.plot(points[x_name], points['errors'] * 100, color=color)

        # Plot formatting
        plt.axhline(0, color='black', linewidth=1)

        # -5 % line (no legend entry), and the safe region (errors above -5 %) shaded up to the top of the plot if wanted
        plt.axhline(-5, color='black', linestyle=':', linewidth=1)
        if show_safe_region:
            y_bottom, y_top = plt.ylim()
            plt.axhspan(-5, y_top, color='green', alpha=0.15, zorder=0, label=r'Safe region ($\varepsilon$ > -5%)')
            plt.ylim(y_bottom, y_top)
            plt.legend(loc="best")  # only the safe region; the slenderness ratios are shown in the colorbar
        plt.xlabel(xlabel)
        plt.ylabel(r'Radial Error, $\varepsilon$ (%)')
        plt.grid(True, alpha=0.3)

        # Colorbar instead of a long legend: one color block per slenderness ratio, labeled with its L/r value
        n = len(slenderness_values)
        color_blocks = plt.cm.ScalarMappable(cmap=ListedColormap(colors), norm=BoundaryNorm(np.arange(n + 1), n))
        colorbar = plt.colorbar(color_blocks, ax=plt.gca(), ticks=np.arange(n) + 0.5, fraction=0.05, pad=0.03)
        colorbar.ax.set_yticklabels([f"{s:g}" for s in slenderness_values])
        colorbar.ax.tick_params(length=0)
        colorbar.set_label(r'$L/r$')
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close()

    #####################################################################
    # One plot per combination, one curve per slenderness ratio
    #####################################################################

    for (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio), errors_by_slenderness in curves.items():

        # Folder for this case: section / bending axis / stories / λ / support
        case_folder = os.path.join(save_folder, frame_name, f"{bending_axis}_axis", f"{no_of_stories}_stories",
                                   f"lambda_{Leaning_column_load_ratio}", support_names[support])
        os.makedirs(case_folder, exist_ok=True)

        # The file name also states every detail, so each figure stays identifiable outside its folder
        base_name = (f"{frame_name}_{bending_axis}_{no_of_stories}stories_{support_names[support]}"
                     f"_lambda{Leaning_column_load_ratio}_{test_analysis}")

        #### Plot 1: errors against P/Py, one curve per slenderness ratio ####
        plot_errors_against(errors_by_slenderness, 'P_over_Py', r'Axial Load Ratio, $P/P_y$',
                            os.path.join(case_folder, f"{base_name}_P_over_Py_vs_error.png"))

        #### Plot 2: errors against Hh/Mp, one curve per slenderness ratio ####
        plot_errors_against(errors_by_slenderness, 'Hh_over_Mp', r'Lateral Load Ratio, $Hh/M_p$',
                            os.path.join(case_folder, f"{base_name}_Hh_over_Mp_vs_error.png"))

        #### Plot 3: heat map against P/Py, one row per slenderness ratio, colored by error range ####
        errors_on_grid = {slenderness_ratio: on_grid(points['P_over_Py'], points['errors'])
                          for slenderness_ratio, points in errors_by_slenderness.items()}
        plot_error_heatmap(P_grid, errors_on_grid, os.path.join(case_folder, f"{base_name}_P_over_Py_vs_error_heatmap.png"),
                           xlabel=r'Axial Load Ratio, $P/P_y$')

    return curves


def plot_interaction_diagrams_for_all_analyses_with_load_combo_info(json_file_path, use_original=True, save=True, show=True, analysis_types=None, load_combo_analysis=None, load_combo_L_over_D_ratio=None, load_combo_E_over_D_ratio=None):

    Folder = Path(json_file_path)

    if not Folder.exists():
        raise FileNotFoundError(f"The specified path does not exist: {Folder}")

    if not Folder.is_dir():
        raise NotADirectoryError(f"The specified path is not a directory: {Folder}")

    json_files = sorted(file_path for file_path in Folder.iterdir() if file_path.is_file() and file_path.suffix.lower() == ".json")

    if not json_files:
        print(f"No JSON files were found in: {Folder}")
        return []

    if use_original:
        alr_h_key = "Original_ALR_H"
        alr_v_key = "Original_ALR_V"
    else:
        alr_h_key = "ALR_H"
        alr_v_key = "ALR_V"

    results = []

    for file_number, file_path in enumerate(json_files, start=1):

        try:
            with open(file_path, "r", encoding="utf-8") as file:
                content = json.load(file)

        except json.JSONDecodeError as error:
            print(f"Skipping invalid JSON file {file_path.name}: {error}")
            continue

        except OSError as error:
            print(f"Could not read {file_path.name}: {error}")
            continue

        data = content.get("data", {})

        frame_id = data.get("frame_id", file_path.stem)
        section_name = data.get("column_section_name", "Unknown section")
        bending_axis = data.get("bending_axes", data.get("bending_axis", "Unknown axis"))
        storey_height = data.get("storey_height", "Unknown height")
        no_of_stories = data.get("no_of_stories", "Unknown number of stories")
        material = data.get("Material", data.get("material", None))

        analyses = [key for key, value in content.items() if key != "data" and isinstance(value, dict) and (analysis_types is None or key in analysis_types)]

        if not analyses:
            print(f"Skipping {file_path.name}: no analyses were found.")
            continue

        fig, ax = plt.subplots(figsize=(8, 6))
        plotted_analyses = []
        line_styles = ["-", "--", "-.", ":"]

        for analysis_index, analysis in enumerate(analyses):

            analysis_data = content[analysis]

            if alr_h_key not in analysis_data or alr_v_key not in analysis_data:
                print(f"Skipping analysis '{analysis}' in {file_path.name}: missing {alr_h_key} or {alr_v_key}.")
                continue

            ALR_H = analysis_data[alr_h_key]
            ALR_V = analysis_data[alr_v_key]

            if ALR_H is None or ALR_V is None:
                print(f"Skipping analysis '{analysis}' in {file_path.name}: interaction data are None.")
                continue

            if len(ALR_H) == 0 or len(ALR_V) == 0:
                print(f"Skipping analysis '{analysis}' in {file_path.name}: interaction data are empty.")
                continue

            if len(ALR_H) != len(ALR_V):
                print(f"Skipping analysis '{analysis}' in {file_path.name}: ALR_H and ALR_V have different lengths.")
                continue

            interaction_diagram = InteractionDiagram2d(ALR_H, ALR_V)

            plt.sca(ax)
            interaction_diagram.plot(label=analysis, linestyle=line_styles[analysis_index % len(line_styles)], linewidth=1.8, alpha=0.9)

            plotted_analyses.append(analysis)

        if not plotted_analyses:
            print(f"Skipping {file_path.name}: no valid interaction curves were found.")
            plt.close(fig)
            continue

        #### Plot load combination points ####

        if load_combo_analysis is not None:

            if load_combo_analysis not in content:
                print(f"Load combination analysis '{load_combo_analysis}' was not found in {file_path.name}.")

            else:
                load_combo_cases = content[load_combo_analysis].get("load_combo_details", {})
                load_combo_points_plotted = False

                for ratio_key, load_combo_case in load_combo_cases.items():
                    stored_L_over_D_ratio = load_combo_case.get("L_over_D_ratio")
                    stored_E_over_D_ratio = load_combo_case.get("E_over_D_ratio")

                    matches_L_over_D = load_combo_L_over_D_ratio is None or stored_L_over_D_ratio == load_combo_L_over_D_ratio
                    matches_E_over_D = load_combo_E_over_D_ratio is None or stored_E_over_D_ratio == load_combo_E_over_D_ratio

                    if not (matches_L_over_D and matches_E_over_D):
                        continue

                    load_combo_results = load_combo_case["load_combo_results"]

                    for load_combo_name, load_combo_result in load_combo_results.items():
                        if load_combo_name in ["Dmax","governing_load_combo"]:
                            continue
                        horizontal_load = load_combo_result["horizontal_load"]
                        vertical_load = load_combo_result["vertical_load"]
                        governing = load_combo_result["governing"]

                        if governing:
                            ax.scatter(horizontal_load, vertical_load, s=50, marker="*", color="red", edgecolor="black", linewidth=0.8, zorder=10, label="_nolegend_")
                        else:
                            ax.scatter(horizontal_load, vertical_load, s=10, marker="o", color="blue", zorder=9, label="_nolegend_")

                        load_combo_points_plotted = True

                if load_combo_points_plotted:
                    ax.scatter([], [], s=140, marker="*", color="red", edgecolor="black", linewidth=0.8, label="Controlling load combination")
        ax.set_xlabel("ALR_H")
        ax.set_ylabel("ALR_V")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.3)
        ax.legend(title="Analysis / Load Combination", loc="best")

        if no_of_stories == 1:
            story_label = "1 story"
        elif isinstance(no_of_stories, (int, float)):
            story_label = f"{no_of_stories} stories"
        else:
            story_label = str(no_of_stories)

        title_lines = [f"{section_name}, axis = {bending_axis}", f"{story_label}, h = {storey_height} m"]

        if material is not None:
            title_lines.append(f"Material = {material}")

        if load_combo_analysis is not None:
            L_D_label = "all" if load_combo_L_over_D_ratio is None else str(load_combo_L_over_D_ratio)
            E_D_label = "all" if load_combo_E_over_D_ratio is None else str(load_combo_E_over_D_ratio)
            title_lines.append(f"Load combinations: {load_combo_analysis}, L/D = {L_D_label}, E/D = {E_D_label}")

        ax.set_title("\n".join(title_lines))
        fig.tight_layout()

        save_path = None

        if save:
            save_folder = os.path.join("Column_Results/Analysis_History", f"{frame_id}")
            os.makedirs(save_folder, exist_ok=True)
            L_D_label = "all" if load_combo_L_over_D_ratio is None else str(load_combo_L_over_D_ratio)
            E_D_label = "all" if load_combo_E_over_D_ratio is None else str(load_combo_E_over_D_ratio)
            filename = f"interaction_diagrams_L_D_{L_D_label}_E_D_{E_D_label}.png"
            save_path = os.path.join(save_folder, filename)
            fig.savefig(save_path, dpi=300, bbox_inches="tight")
            print(f"[{file_number}/{len(json_files)}] Saved to: {save_path}")

        if show:
            plt.show()
        else:
            plt.close(fig)

def plot_governing_D_max_vs_E_over_D_for_all_analyses(json_file_path, save=True, show=True, analysis_types=None, L_over_D_ratios=None, E_over_D_ratios=None):

    load_combo_colors = {"1.4D": "red", "1.2D+1.6L": "blue", "1.2D+L+E": "green", "0.9D+E": "orange"}
    linestyles = ['-', '--', '-.', ':']

    for file_path in sorted(Path(json_file_path).iterdir()):
        if not file_path.is_file() or file_path.suffix.lower() != ".json": continue
        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)

        data = content.get("data", {})
        frame_id = data.get("frame_id", file_path.stem)
        section_name = data.get("column_section_name", "Unknown section")
        bending_axis = data.get("bending_axes", data.get("bending_axis", "Unknown axis"))
        storey_height = data.get("storey_height", "Unknown height")
        no_of_stories = data.get("no_of_stories", "Unknown number of stories")
        material = data.get("Material", data.get("Steel_Grade", None))

        analyses = [key for key, value in content.items() if key != "data" and isinstance(value, dict) and "load_combo_details" in value and (analysis_types is None or key in analysis_types)]

        if not analyses:
            print(f"Skipping {file_path.name}: no analyses with load combination details were found.")
            continue

        save_folder = Path("Column_Results/Analysis_History") / str(frame_id) / "D_max_vs_E_over_D_plots"
        if save: save_folder.mkdir(parents=True, exist_ok=True)

        for L_over_D in L_over_D_ratios:
            RESULTS = {}
            RESULTS['L_over_D'] = L_over_D
            print(f"Analysis for {L_over_D} running")
            fig, ax = plt.subplots(figsize=(8, 6))
            analysis_handles = []
            for i, analysis in enumerate(analyses):
                results = get_Dmax_EoverD_LoverD(content, analysis_type=analysis, L_over_D_ratios=[L_over_D], E_over_D_ratios=E_over_D_ratios)
                RESULTS[analysis] = {}
                RESULTS[analysis]['E_over_D'] = [v['E_over_D_ratio'] for v in results.values()]
                RESULTS[analysis]['Dmax'] = [v['Dmax'] for v in results.values()]
                RESULTS[analysis]['Governing_load_combo'] = [v['Governing_Load_Combo'] for v in results.values()]

                E_over_D = np.array(RESULTS[analysis]['E_over_D'])
                Dmax = np.array(RESULTS[analysis]['Dmax'])
                governing_combos = RESULTS[analysis]['Governing_load_combo']
                if len(E_over_D) == 0: continue
                sorted_indices = np.argsort(E_over_D)
                line, = ax.plot(E_over_D[sorted_indices], Dmax[sorted_indices], linestyle=linestyles[i % len(linestyles)], linewidth=1.8, label=analysis)
                ax.scatter(E_over_D, Dmax, c=[load_combo_colors.get(combo, 'gray') for combo in governing_combos], s=15, zorder=3)

                analysis_handles.append(line)

            ax.set_xlabel('E/D Ratio')
            ax.set_ylabel('D_max')
            ax.set_title(f'L/D = {L_over_D}')
            ax.grid(True, alpha=0.3)

            combo_handles = [Line2D([0], [0], marker='o', color='none', markerfacecolor=color, markersize=8, linestyle='None', label=combo) for combo, color in load_combo_colors.items()]
            if analysis_handles:
                legend1 = ax.legend(handles=analysis_handles, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=len(analysis_handles), frameon=False)
                ax.add_artist(legend1)

            ax.legend(handles=combo_handles, loc='upper center', bbox_to_anchor=(0.5, -0.25), ncol=len(combo_handles), frameon=False)
            fig.subplots_adjust(bottom=0.30)

            if save: fig.savefig(save_folder / f'Dmax_vs_EoverD_LoverD_{L_over_D:.4f}.png', dpi=300, bbox_inches='tight')
            if show: plt.show()
            plt.close(fig)

def plot_theta_vs_del2_over_del1_for_all_analyses(json_file_path, cap=5, save=True, show=False):

    Folder = Path(json_file_path)
    results = []
    line_styles = ['-', '--', '-.', ':']

    for file_path in tqdm(sorted(Folder.glob("*.json")), desc="Processing Frames", unit="frame"):

        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)

        # Frame details
        data = content['data']
        frame_id = data['Frame_id']
        section_name = data['column_section']['common_and_exceptions']['common'][0]
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]
        storey_height = data['storey_height'][0]
        no_of_stories = len(data['storey_height'])

        plt.figure(figsize=(8, 6))
        plotted_analyses = []

        # Plot each analysis
        analyses = [key for key, value in content.items() if key != 'data' and isinstance(value, dict)]

        for i, analysis in enumerate(analyses):

            if 'del2_over_del1_results' not in content[analysis]:
                continue

            theta = content[analysis]['del2_over_del1_results']['Theta']
            del2_over_del1 = content[analysis]['del2_over_del1_results']['del2_over_del1']
            del2_over_del1_capped = [min(x, cap) for x in del2_over_del1]

            plt.plot(theta, del2_over_del1_capped, label=analysis, linestyle=line_styles[i % len(line_styles)], linewidth=1.5)
            plotted_analyses.append(analysis)

        if not plotted_analyses:
            plt.close()
            continue

        # Plot formatting
        plt.xlabel(r'$\theta$ (degrees)')
        plt.ylabel(r'$\Delta_2/\Delta_1$')
        plt.title(f'{section_name}, axis = {bending_axis}\n{no_of_stories} stories, h = {storey_height} m')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()

        # Save figure
        save_path = None

        if save:
            save_folder = os.path.join("Column_Results", "Analysis_History", str(frame_id))
            os.makedirs(save_folder, exist_ok=True)
            save_path = os.path.join(save_folder, f"{frame_id}_theta_vs_del2_over_del1.png")
            plt.savefig(save_path, dpi=300, bbox_inches='tight')

        if show:
            plt.show()
        else:
            plt.close()

        results.append({'frame_id': frame_id, 'analyses': plotted_analyses, 'save_path': save_path})

    return results

def plot_normalized_axial_load_vs_del2_over_del1_comparison(json_file_path, analysis_types, cap=5,
                                            frame_names_list=None,
                                            slenderness_ratios_list=None,
                                            no_of_stories_list=None,
                                            bending_axes_list=None,
                                            support_list=None,
                                            leaning_column_load_ratio_list=None,
                                            save=True, show=False, figure_size=SSRC_FIGURE_SIZE):
    """Axial load ratio P/Py (y-axis) against del2/del1 (x-axis) for all the selected cases in one figure, in the SSRC style.
    P/Py = ALR_V * D_floor_intensity / (Fy * Ag), the same normalization as the interaction diagrams.
    One case = one JSON file (section, axis, support, stories, lambda and L/r).
    Colors show the cases and line styles the analyses. The legend only lists the details that differ between the cases.
    Points with del2/del1 above cap are left out, so that very large values near instability do not squash the plot."""

    plt.rcParams.update(SSRC_STYLE)
    colors = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"]
    line_styles = ['-', '--', ':', '-.']
    legend_names = {"GNA_Notional_Loads": "GNA_NL"}
    support_names = {"p": "Pinned", "f": "Fixed"}

    cases = []        # one (details, del2/del1 results of each analysis) for every selected file
    found_cases = []  # every case found in the folder that matches the filters
    problems = []     # every requested case or result that was not found

    for file_path in tqdm(sorted(Path(json_file_path).glob("*.json")), desc="Processing Frames", unit="frame"):
        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)
        data = content['data']

        #### Read structural parameters from json file ###
        frame_name = data['column_section']['common_and_exceptions']['common'][0]
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]
        no_of_stories = len(data["storey_height"])
        support = data["support"]
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        Leaning_column_load_ratio = round(Leaning_column_load_ratio, 2)
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = round(data["storey_height"][0] / r, 1)  # rounded to remove float noise
        Base_vertical_load = data["D_floor_intensity"]
        Fy = Material_Info[data['Steel_Grade']]['Fy']
        Py = Fy * wide_flange_database[frame_name]['A'] * inch**2

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (slenderness_ratios_list is None or slenderness_ratio in slenderness_ratios_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        and (leaning_column_load_ratio_list is None or Leaning_column_load_ratio in leaning_column_load_ratio_list)
                        )
        if not matches_filter:
            continue

        details = {'section': frame_name, 'axis': bending_axis, 'support': support, 'stories': no_of_stories,
                   'lambda': Leaning_column_load_ratio, 'slenderness': slenderness_ratio}
        found_cases.append(details)

        #### Check that every analysis has del2/del1 results in this file ####
        missing_analyses = [analysis for analysis in analysis_types
                            if analysis not in content or 'del2_over_del1_results' not in content[analysis]]
        if missing_analyses:
            problems.append(f"No del2/del1 results for {', '.join(missing_analyses)} in {file_path.name}")
            continue

        # For each analysis: the axial load ratio P/Py and del2/del1 of every point on its interaction diagram
        results = {}
        for analysis in analysis_types:
            del2_over_del1_results = content[analysis]['del2_over_del1_results']
            P_over_Py = [ALR_V * Base_vertical_load / Py for ALR_V in del2_over_del1_results['ALR_V']]
            results[analysis] = (P_over_Py, del2_over_del1_results['del2_over_del1'])
        cases.append((details, results))

    #### Stop if any requested case or result was not found ####
    # Every combination of the lists that were given must have a json file
    requested = {'section': frame_names_list, 'stories': no_of_stories_list, 'axis': bending_axes_list,
                 'support': support_list, 'slenderness': slenderness_ratios_list, 'lambda': leaning_column_load_ratio_list}
    given = {name: values for name, values in requested.items() if values is not None}
    found = {tuple(case[name] for name in given) for case in found_cases}
    for combination in itertools.product(*given.values()):
        if combination not in found:
            problems.append("No json file for " + ", ".join(f"{name} = {value}" for name, value in zip(given, combination)))

    if problems:
        raise ValueError(f"{len(problems)} requested results were not found:\n" + "\n".join(problems))
    if not cases:
        raise ValueError("No json files match the selected filters")

    #####################################################################
    # One figure: color = case, line style = analysis
    #####################################################################

    cases.sort(key=lambda case: tuple(case[0].values()))  # e.g. in order of slenderness ratio, not of file name

    # More cases than colors: use a color scale instead, so that every case keeps its own color
    case_colors = colors if len(cases) <= len(colors) else plt.cm.viridis(np.linspace(0, 0.9, len(cases)))

    plt.figure(figsize=figure_size)
    for case_number, (details, results) in enumerate(cases):
        for i, analysis in enumerate(analysis_types):
            P_over_Py = np.array(results[analysis][0], dtype=float)
            del2_over_del1 = np.array(results[analysis][1], dtype=float)
            below_cap = del2_over_del1 <= cap  # points above the cap (near instability) are left out
            plt.plot(del2_over_del1[below_cap], P_over_Py[below_cap], color=case_colors[case_number],
                     linestyle=line_styles[i % len(line_styles)], marker="o", markersize=1.5)  # line and its points

    plt.xlabel(r'$\Delta_2/\Delta_1$')
    plt.ylabel(r'Axial Load Ratio, $P/P_y$')
    plt.grid(True, alpha=0.3)

    # Legend: one colored entry per case (only the details that differ between the cases), one black entry per analysis
    def describe(key, value):
        """Text for one detail of a case in the legend."""
        if key == 'axis':
            return f"{value}-axis"
        if key == 'support':
            return support_names[value]
        if key == 'stories':
            return f"{value} {'story' if value == 1 else 'stories'}"
        if key == 'lambda':
            return f"LCLR {value:g}"
        if key == 'slenderness':
            return rf"$L/r$ = {value:g}"
        return value  # section

    differing_keys = [key for key in cases[0][0] if len({details[key] for details, _ in cases}) > 1]
    if differing_keys:
        for case_number, (details, _) in enumerate(cases):
            plt.plot([], [], color=case_colors[case_number], label=", ".join(describe(key, details[key]) for key in differing_keys))
    if len(analysis_types) > 1:
        for i, analysis in enumerate(analysis_types):
            plt.plot([], [], color='black', linestyle=line_styles[i % len(line_styles)],
                     label=legend_names.get(analysis, analysis))
    if differing_keys or len(analysis_types) > 1:
        plt.legend(loc="best")

    #### Save, with every filter in the file name ####
    if save:
        def name_part(values):
            """Text for one filter in the file name: All, or the values joined by +."""
            return "All" if values is None else "+".join(str(v) for v in values)

        section_text = name_part(frame_names_list)
        if frame_names_list is not None and len(frame_names_list) > 1:
            section_text = f"{len(frame_names_list)}sections"
        file_name = (f"{section_text}_axis_{name_part(bending_axes_list)}_stories_{name_part(no_of_stories_list)}"
                     f"_support_{name_part(support_list)}_LCLR_{name_part(leaning_column_load_ratio_list)}"
                     f"_SR_{name_part(slenderness_ratios_list)}_P_over_Py_vs_del2_over_del1")
        save_folder = os.path.join("Column_Results", "P_over_Py_vs_del2_over_del1")
        os.makedirs(save_folder, exist_ok=True)
        for extension in ["png", "pdf", "svg"]:
            plt.savefig(os.path.join(save_folder, f"{file_name}.{extension}"), dpi=300, bbox_inches="tight")

    if show:
        plt.show()
    plt.close()

    return cases

def plot_theta_vs_error_all_analyses(json_file_path, benchmark_analysis, test_analyses):

    Folder = Path(json_file_path)
    theta_list = np.linspace(0, 90, 181)

    for file_path in tqdm(sorted(Folder.glob("*.json")), desc="Processing Frames", unit="frame"):

        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)

        frame_id = content['data']['Frame_id']

        # Benchmark interaction diagram
        benchmark_ALR_H = content[benchmark_analysis]['Original_ALR_H']
        benchmark_ALR_V = content[benchmark_analysis]['Original_ALR_V']
        benchmark_interaction_diagram = InteractionDiagram2d(benchmark_ALR_H, benchmark_ALR_V)

        plt.figure(figsize=(8, 6))

        # Compare benchmark with each test analysis
        for test_analysis in test_analyses:

            test_ALR_H = content[test_analysis]['Original_ALR_H']
            test_ALR_V = content[test_analysis]['Original_ALR_V']
            test_interaction_diagram = InteractionDiagram2d(test_ALR_H, test_ALR_V)

            errors = benchmark_interaction_diagram.compare_two(test_interaction_diagram, theta_list, degrees=True)

            plt.plot(theta_list, np.array(errors) * 100, label=test_analysis, linewidth=1.5)

        # Plot formatting
        plt.axhline(0, color='black', linewidth=1)
        plt.xlabel(r'$\theta$ (degrees)')
        plt.ylabel('Radial Error (%)')
        plt.title(f'{frame_id}: {benchmark_analysis} vs Test Analyses')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()

        save_folder = os.path.join("Column_Results", "Analysis_History", str(frame_id))
        os.makedirs(save_folder, exist_ok=True)
        plt.savefig(os.path.join(save_folder, f"{frame_id}_theta_vs_error.png"), dpi=300, bbox_inches='tight')
        plt.close()


def plot_slenderness_ratio_vs_del2_over_del1_vs_error_contour_plots(
    json_file_path, benchmark_analysis, test_analysis,
    frame_names_list=None, no_of_stories_list=None,
    bending_axes_list=None, support_list=None,
    min_error=-6, max_error=-1, save=True, show=False):

    save_folder = os.path.join("Column_Results", "slenderness_ratio_vs_del2_over_del1_vs_error_contour_plots")

    Folder = Path(json_file_path)
    slenderness_ratio = []
    del2_over_del1_list = []
    error_list = []

    json_files = list(Folder.glob("*.json"))

    for file_path in tqdm(json_files, desc="Processing Frames", unit="frame"):

        tqdm.write(f"Parsing: {file_path.name}")

        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)

        # Read structural parameters
        frame_name = content['data']['column_section']['common_and_exceptions']['common'][0]
        bending_axis = content['data']['column_section']['common_and_exceptions']['common'][1]
        storey_height = content['data']['storey_height'][0]
        no_of_stories = len(content['data']['storey_height'])
        support = content['data']['support']

        # Apply filters
        matches_filter = (
            (frame_names_list is None or frame_name in frame_names_list)
            and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
            and (bending_axes_list is None or bending_axis in bending_axes_list)
            and (support_list is None or support in support_list)
        )

        if not matches_filter:
            continue

        # Calculate slenderness ratio
        r = (wide_flange_database[frame_name]['rx'] if bending_axis == 'x' else wide_flange_database[frame_name]['ry']) * inch
        slenderness_ratio.append(storey_height / r)

        # Benchmark interaction diagram
        benchmark_ALR_H = content[benchmark_analysis]['Original_ALR_H']
        benchmark_ALR_V = content[benchmark_analysis]['Original_ALR_V']
        benchmark_interaction_diagram = InteractionDiagram2d(benchmark_ALR_H, benchmark_ALR_V)

        # Test interaction diagram
        test_ALR_H = content[test_analysis]['Original_ALR_H']
        test_ALR_V = content[test_analysis]['Original_ALR_V']
        test_interaction_diagram = InteractionDiagram2d(test_ALR_H, test_ALR_V)

        # Get theta and displacement amplification
        test_results = content[test_analysis]['del2_over_del1_results']
        angles = test_results['Theta']
        del2_over_del1 = test_results['del2_over_del1']

        # Calculate radial errors
        errors = benchmark_interaction_diagram.compare_two(test_interaction_diagram, angles, degrees=True)

        del2_over_del1_list.append(del2_over_del1)
        error_list.append(errors)

    # Flatten data
    if not slenderness_ratio:
        print("No frames matched the specified filters.")
        return

    X = np.concatenate([np.full(len(values), slenderness) for slenderness, values in zip(slenderness_ratio, del2_over_del1_list)])
    Y = np.concatenate(del2_over_del1_list)
    Z = np.concatenate(error_list) * 100

    # Filter based on radial error only
    if min_error >= max_error:
        raise ValueError("min_error must be smaller than max_error.")

    valid = np.isfinite(X) & np.isfinite(Y) & np.isfinite(Z) & (Z >= min_error) & (Z <= max_error)
    X, Y, Z = X[valid], Y[valid], Z[valid]

    if len(X) < 3 or len(np.unique(X)) < 2 or len(np.unique(Y)) < 2:
        print("Insufficient data for contour plotting after filtering.")
        return

    # Create interpolation grid
    x_grid = np.linspace(np.min(X), np.max(X), 200)
    y_grid = np.linspace(np.min(Y), np.max(Y), 200)
    Xg, Yg = np.meshgrid(x_grid, y_grid)
    Zg = griddata((X, Y), Z, (Xg, Yg), method='linear')

    # Contour plot
    plt.figure(figsize=(8, 6))
    levels = np.linspace(min_error, max_error, 21)
    cs = plt.contour(Xg, Yg, Zg, levels=levels, cmap='viridis')
    plt.clabel(cs, inline=True, fontsize=10, fmt='%g')

    plt.xlabel('Member Slenderness, L/r')
    plt.ylabel(r'Ratio of Second-Order Drift to First-Order Drift, $\Delta_2/\Delta_1$')
    plt.title(f'{benchmark_analysis} vs {test_analysis}')
    plt.xlim(np.min(X), np.max(X))
    plt.ylim(np.min(Y), np.max(Y))
    plt.tight_layout()

    # Save figure
    if save:
        os.makedirs(save_folder, exist_ok=True)
        plt.savefig(os.path.join(save_folder, f'{benchmark_analysis}_vs_{test_analysis}_contour_lines.png'), dpi=300, bbox_inches='tight')

    if show:
        plt.show()
    else:
        plt.close()

def plot_error_vs_del2_over_del1(json_file_path, test_analysis, benchmark_analysis='GMNIA', cap=3,
                                 frame_names_list=None, slenderness_ratios_list=None,
                                 no_of_stories_list=None, bending_axes_list=None,
                                 support_list=None, leaning_column_load_ratio_list=None,
                                 save=True, show=False):

    plt.rcParams.update(SSRC_STYLE)
    Folder = Path(json_file_path)
    save_folder = os.path.join("Column_Results", "error_vs_del2_over_del1")
    support_names = {"p": "Pinned", "f": "Fixed"}

    # One plot for each (section, bending axis, stories, support, λ); inside it, one curve per slenderness ratio
    curves = {}

    for file_path in tqdm(sorted(Folder.glob("*.json")), desc=f"Processing {test_analysis}", unit="frame"):

        with open(file_path, "r", encoding="utf-8") as file:
            content = json.load(file)

        # Frame details
        data = content['data']
        frame_name = data['column_section']['common_and_exceptions']['common'][0]
        bending_axis = data['column_section']['common_and_exceptions']['common'][1]
        storey_height = data['storey_height'][0]
        no_of_stories = len(data['storey_height'])
        support = data['support']
        Leaning_column_load_ratio = 0
        if data["Leaning_column"]:
            Leaning_column_load_ratio = data["Leaning_column_floor_load"] / data["D_floor_intensity"]
        Leaning_column_load_ratio = round(Leaning_column_load_ratio, 2)

        # Slenderness ratio
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = round(storey_height / r, 1)  # rounded to remove float noise

        # Apply filters
        matches_filter = (
            (frame_names_list is None or frame_name in frame_names_list)
            and (slenderness_ratios_list is None or slenderness_ratio in slenderness_ratios_list)
            and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
            and (bending_axes_list is None or bending_axis in bending_axes_list)
            and (support_list is None or support in support_list)
            and (leaning_column_load_ratio_list is None or Leaning_column_load_ratio in leaning_column_load_ratio_list)
        )

        if not matches_filter:
            continue

        # Interaction diagrams
        benchmark = InteractionDiagram2d(content[benchmark_analysis]['Original_ALR_H'], content[benchmark_analysis]['Original_ALR_V'])
        test = InteractionDiagram2d(content[test_analysis]['Original_ALR_H'], content[test_analysis]['Original_ALR_V'])

        # Calculate errors
        theta = content[test_analysis]['del2_over_del1_results']['Theta']
        del2_over_del1 = np.array(content[test_analysis]['del2_over_del1_results']['del2_over_del1'], dtype=float)
        errors = np.array(benchmark.compare_two(test, theta, degrees=True), dtype=float)

        # Filter invalid data and values exceeding cap
        valid = np.isfinite(del2_over_del1) & np.isfinite(errors) & (del2_over_del1 <= cap)
        X, Y = del2_over_del1[valid], errors[valid]

        if X.size == 0:
            continue  # no valid Δ2/Δ1 values below the cap

        # Sort data for continuous curves
        order = np.argsort(X)
        key = (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio)
        if key not in curves:
            curves[key] = {}
        curves[key][slenderness_ratio] = (X[order], Y[order])

    if not curves:
        raise ValueError(f"No files in '{json_file_path}' match the selected filters. Check the filter lists "
                         f"(slenderness ratios are rounded to 1 decimal, λ to 2 decimals).")

    #####################################################################
    # One plot per combination, one curve per slenderness ratio
    #####################################################################

    for (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio), curves_by_slenderness in curves.items():

        slenderness_values = sorted(curves_by_slenderness)
        colors = plt.cm.viridis(np.linspace(0, 0.9, len(slenderness_values)))  # dark = stocky, light = slender

        plt.figure(figsize=SSRC_FIGURE_SIZE)

        for slenderness_ratio, color in zip(slenderness_values, colors):
            X, Y = curves_by_slenderness[slenderness_ratio]
            plt.plot(X, Y * 100, color=color)

        # Plot formatting
        plt.axhline(0, color='black', linewidth=1)

        # Safe region: errors above -5 %, shaded from -5 % to the top of the plot
        y_bottom, y_top = plt.ylim()
        plt.axhspan(-5, y_top, color='green', alpha=0.15, zorder=0, label=r'Safe region ($\varepsilon$ > -5%)')
        plt.ylim(y_bottom, y_top)
        plt.xlabel(r'$\Delta_2/\Delta_1$')
        plt.ylabel(r'Radial Error, $\varepsilon$ (%)')
        plt.grid(True, alpha=0.3)
        plt.legend(loc="best")  # only the safe region entry; the slenderness ratios are shown in the colorbar

        # Colorbar instead of a long legend: one color block per slenderness ratio, labeled with its L/r value
        n = len(slenderness_values)
        color_blocks = plt.cm.ScalarMappable(cmap=ListedColormap(colors), norm=BoundaryNorm(np.arange(n + 1), n))
        colorbar = plt.colorbar(color_blocks, ax=plt.gca(), ticks=np.arange(n) + 0.5, fraction=0.05, pad=0.03)
        colorbar.ax.set_yticklabels([f"{s:g}" for s in slenderness_values])
        colorbar.ax.tick_params(length=0)
        colorbar.set_label(r'$L/r$')

        # Folder for this case: section / bending axis / stories / λ / support (same as the theta plots)
        case_folder = os.path.join(save_folder, frame_name, f"{bending_axis}_axis", f"{no_of_stories}_stories",
                                   f"lambda_{Leaning_column_load_ratio}", support_names[support])
        base_name = (f"{frame_name}_{bending_axis}_{no_of_stories}stories_{support_names[support]}"
                     f"_lambda{Leaning_column_load_ratio}_{test_analysis}_error_vs_del2_over_del1")
        if save:
            os.makedirs(case_folder, exist_ok=True)
            plt.savefig(os.path.join(case_folder, f"{base_name}.png"), dpi=300, bbox_inches='tight')

        if show:
            plt.show()
        else:
            plt.close()

        #### Plot 2: heat map, one row per slenderness ratio, colored by error range ####
        # Each frame has its own Δ2/Δ1 values, so every curve is interpolated onto one common Δ2/Δ1 grid.
        # Cells beyond a curve's own Δ2/Δ1 range (e.g. above the cap) stay empty (NaN).
        all_X = np.concatenate([X for X, Y in curves_by_slenderness.values()])
        x_grid = np.linspace(all_X.min(), all_X.max(), 181)
        errors_on_grid = {}
        for slenderness_ratio, (X, Y) in curves_by_slenderness.items():
            errors_on_grid[slenderness_ratio] = np.interp(x_grid, X, Y, left=np.nan, right=np.nan)

        heatmap_path = os.path.join(case_folder, f"{base_name}_heatmap.png") if save else None
        plot_error_heatmap(x_grid, errors_on_grid, heatmap_path, xlabel=r'$\Delta_2/\Delta_1$', show=show)



if __name__ == "__main__":
    json_file_path="Column_Results/json_files_copy"
    column_section_names=['W14X43','W14X120','W14X311','W14X730','W18X311','W21X62','W40X264','W40X392','W40X593']
    column_section_names=['W14X311']
    column_section_names=['W14X43','W14X120','W14X311','W14X730','W18X311','W21X62','W40X264','W40X392','W40X593']
    # column_section_names=['W14X120','W14X311','W14X730','W18X311','W40X392','W40X593']
    column_section_names=['W14X311']
    # plot_interaction_diagrams_for_all_analyses(json_file_path)

    # results=structural_parameter_vs_radial_error_multiple_temp(json_file_path,analysis_types=['GMNIA','GNA','GNA_Notional_Loads'],PARAMETER='slenderness_ratio',plot_interaction_diagram=False,
    #                                                     frame_names_list=column_section_names,
    #                                                         no_of_stories_list=[1],bending_axes_list=['x'],slenderness_ratios_list=[10,20,30,40,50,60,70,80,90,100],
    #                                                         support_list=['f'],leaning_column_load_ratio_list=[0,1,2]) 

    # results=structural_parameter_vs_radial_error_multiple_temp(json_file_path,analysis_types=['GMNIA','GNA','GNA_Notional_Loads'],PARAMETER='slenderness_ratio',plot_interaction_diagram=False,
    #                                                     frame_names_list=column_section_names,
    #                                                         no_of_stories_list=[1],bending_axes_list=['x'],slenderness_ratios_list=[10,20,30,40,50,60,70,80,90,100],
    #                                                         support_list=['p'],leaning_column_load_ratio_list=[0,1,2,3],figure_size=SSRC_FIGURE_SIZE_LARGE) 
    
    # plot_normalized_axial_load_vs_del2_over_del1_comparison(json_file_path, analysis_types=['GNA','GNA_Notional_Loads'],
    #                                         frame_names_list=['W14X311'],cap=3, slenderness_ratios_list=[ 40],bending_axes_list=['x'],support_list=['p'],
    #                                         no_of_stories_list=[1], leaning_column_load_ratio_list=[0], show=False)



    plot_normalized_axial_load_vs_error_by_slenderness(json_file_path,test_analysis='GNA',benchmark_analysis='GMNIA',frame_names_list=column_section_names,slenderness_ratios_list=[10,20,30,40,50,60,70,80,90,100],
                                        no_of_stories_list=[1],bending_axes_list=['x'],support_list=['p'],leaning_column_load_ratio_list=[1],no_of_points=1000,show_safe_region=False)
        


    # compute_del2_over_del1(json_file_path,theta_list)

    # for section in column_section_names:
    #     plot_error_vs_del2_over_del1(json_file_path, test_analysis='GNA', cap=200,
    #                              frame_names_list=[section], slenderness_ratios_list=[20,30,40,50,60,70,80,90,100],
    #                              no_of_stories_list=[1], bending_axes_list=['y'],
    #                              support_list=['f'], leaning_column_load_ratio_list=[0])
        

#     plot_interaction_diagram_comparison(json_file_path, [

#         {"frame_name": "W14X730", "bending_axis": "x", "no_of_stories": 1, "support": "p",
#         "slenderness_ratio": 20, "Leaning_column_load_ratio": 0},
#         {"frame_name": "W14X730", "bending_axis": "x", "no_of_stories": 1, "support": "p",
#         "slenderness_ratio": 30, "Leaning_column_load_ratio": 0},
#         {"frame_name": "W14X730", "bending_axis": "x", "no_of_stories": 1, "support": "p",
#         "slenderness_ratio":40, "Leaning_column_load_ratio": 0},
# ],
#         analysis_types=['GNA','GMNIA']) 

