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
import plotly.graph_objects as go
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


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
SSRC_FIGURE_SIZE = (3.3, 2.6)  # inches; gives a plot area of about 2.6 x 2.0 in, as in the SSRC 2024 paper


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
        Leaning_column_load_ratio = round(Leaning_column_load_ratio, 2)
        r = wide_flange_database[frame_name]["rx" if bending_axis == "x" else "ry"] * inch
        slenderness_ratio = round(storey_height / r, 1)  # rounded to remove float noise
        plt.figure(figsize=SSRC_FIGURE_SIZE)
        i = 0
        for analysis, results in content.items():
            if analysis == "data" or (analysis_types is not None and analysis not in analysis_types):
                continue
            if not isinstance(results, dict) or results.get(h_key) is None or results.get(v_key) is None:
                continue
            curve_label = legend_names.get(analysis, analysis)
            InteractionDiagram2d(results[h_key], results[v_key]).plot(label=curve_label, color=colors[i % len(colors)], linestyle="-", marker="o", markersize=1.5)
            i += 1
        plt.xlabel(r"Horizontal Load Ratio, $\mathrm{ALR}_{H}$")
        plt.ylabel(r"Vertical Load Ratio, $\mathrm{ALR}_{V}$")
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

def structural_parameter_vs_radial_error_multiple(json_file_path, analysis_types, PARAMETER='slenderness_ratio', plot_interaction_diagram=False,
                                      frame_names_list=None,
                                      storey_heights_list=None,
                                      no_of_stories_list=None,
                                      bending_axes_list=None,
                                      support_list=None, **kwargs):

    if len(analysis_types) < 2:
        print(analysis_types)
        raise ValueError("At least two analysis types must be provided.")

    analysis1 = analysis_types[0]

    save_folder=os.path.join("Column_Results",f"parametric{PARAMETER} vs max radial error")
    results_data = []
 
    Folder=Path(json_file_path)
    for file_path in Folder.iterdir():
        with open(file_path, "r", encoding="utf-8") as file:
            content = file.read()
        content=json.loads(content)

        #### Read structural parameters from json file ###
        frame_id = content['data']['Frame_id']
        frame_name = content['data']['column_section']['common_and_exceptions']['common'][0]  ### !!!! This works only for MFColumn Results
        bending_axis = content['data']['column_section']['common_and_exceptions']['common'][1]### !!!! This works only for MFColumn Results
        storey_height = content['data']["storey_height"][0]
        no_of_stories = len(content['data']["storey_height"])
        support = content['data']["support"]

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (storey_heights_list is None or storey_height in storey_heights_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        )

        if not matches_filter:
            continue

        ##### Get section properties from aisc database ####
        r=(wide_flange_database[frame_name]['rx'] if bending_axis=='x' else wide_flange_database[frame_name]['ry'])* inch


        # Extract ALR values for reference analysis
        analysis1_ALR_H = content[analysis1]['Original_ALR_H']
        analysis1_ALR_V = content[analysis1]['Original_ALR_V']
    
        analysis1_interaction_diagram = InteractionDiagram2d(analysis1_ALR_H, analysis1_ALR_V)


        #####################################################################
        # Compare analysis1 with every other analysis provided
        #####################################################################

        for analysis2 in analysis_types[1:]:

            analysis2_ALR_H = content[analysis2]['Original_ALR_H']
            analysis2_ALR_V = content[analysis2]['Original_ALR_V']

            analysis2_interaction_diagram = InteractionDiagram2d(analysis2_ALR_H, analysis2_ALR_V)
            
            theta_list = np.linspace(0, 90, 1000) 
            errors = analysis1_interaction_diagram.compare_two(analysis2_interaction_diagram, theta_list, degrees=True)

            # plt.figure(figsize=(7, 6))
            # plt.plot(theta_list, errors)
            # plt.xlabel('Theta (radians)')
            # plt.ylabel('Radial Error')
            # plt.title(f'Radial Error vs Theta ({analysis1} vs {analysis2})')
            # plt.grid()
            # plt.show()

            # input()
            

            max_positive_error=np.max(errors)
            id_max_positive=np.argmax(errors)
            min_negative_error=np.min(errors)
            id_min_negative=np.argmin(errors)
            theta_min_error = theta_list[id_min_negative]
            theta_max_error = theta_list[id_max_positive]

            d_min=analysis2_interaction_diagram.radial_distance(theta_min_error, degrees=True)
            d_max=analysis1_interaction_diagram.radial_distance(theta_max_error,degrees=True)


            if plot_interaction_diagram:

                fig_interaction, ax = plt.subplots(figsize=(7, 6))
                plt.sca(ax)

                analysis1_interaction_diagram.plot('-r', label=analysis1)
                analysis2_interaction_diagram.plot('-b', label=analysis2)

                x_min=[0,d_min*np.cos(np.radians(theta_min_error))]
                y_min=[0,d_min*np.sin(np.radians(theta_min_error))]

                x_max=[0,d_max*np.cos(np.radians(theta_max_error))]
                y_max=[0,d_max*np.sin(np.radians(theta_max_error))]

                ax.plot(x_min, y_min, color='green', linestyle='--', linewidth=2, label=f'Max Unconservative Error ({min_negative_error:.4f})')

                ax.plot(x_max, y_max, color='magenta', linestyle='-.', linewidth=2, label=f'Max Conservative Error ({max_positive_error:.4f})')

                plt.legend()
                plt.title(f'Interaction Diagram for Frame {frame_id}')
                plt.xlabel('ALR_H')
                plt.ylabel('ALR_V')
                plt.grid()
                interaction_diagram_save_path=os.path.join("Column_Results/Analysis_History", f"{frame_id}")
                os.makedirs(interaction_diagram_save_path, exist_ok=True)
                plt.savefig(os.path.join(interaction_diagram_save_path, f'interaction_diagram_{frame_id}_{analysis1}_vs_{analysis2}.png'))
                plt.close()

            if PARAMETER.lower()=='slenderness_ratio':
                parameter = storey_height / r
            
            # Store data as dictionary for DataFrame
            results_data.append({
                'frame': frame_id,
                'section': frame_name,
                'axis': bending_axis,
                'stories': no_of_stories,
                'height': storey_height,
                'support': support,
                'radius_of_gyration': r,
                f'{PARAMETER}': parameter,
                'comparison': f'{analysis1} vs {analysis2}',
                'max_positive_error': max_positive_error,
                'min_negative_error':min_negative_error
            })
    
    # Create DataFrame from results
    results_df = pd.DataFrame(results_data)
    
    # Define hover data with formatting
    hover_data_config = {
        'section': True, 
        'axis': True, 
        'stories': True, 
        'height': ':.3f',
        'support': True,
        'radius_of_gyration': ':.3f',
        f'{PARAMETER}': ':.3f',
        'comparison': True,
        'max_positive_error': ':.6f',
        'min_negative_error':':.6f'
    }


    #####################################################################
    # Create one scatter plot for each comparison and combine them
    #####################################################################

    fig = None

    colors = px.colors.qualitative.Plotly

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

        # Give this comparison its own color and legend name
        for trace in temp_fig.data:
            trace.name = comparison_name
            trace.showlegend = True
            trace.marker.color = colors[i % len(colors)]

        # First comparison becomes the main figure
        if fig is None:
            fig = temp_fig

        # Add subsequent comparisons to the same figure
        else:
            for trace in temp_fig.data:
                fig.add_trace(trace)


    os.makedirs(save_folder, exist_ok=True)
    
    # Define common base filename
    base_filename = f"{PARAMETER}_vs_min_radial_error_{analysis1}_vs_{'_'.join(analysis_types[1:])}"
    
    # 1. Save as interactive HTML 
    html_path = os.path.join(save_folder, f"{base_filename}.html")
    fig.write_html(html_path)
    print(f"Interactive plot saved to: {html_path}")
    
    png_path = os.path.join(save_folder, f"{base_filename}.png")
    
    fig.write_image(png_path, width=1000, height=600) 
    print(f"Static PNG image saved to: {png_path}")
    fig.show()
    
    return results_df, fig

def structural_parameter_vs_radial_error_multiple_temp(json_file_path, analysis_types, PARAMETER='slenderness_ratio', plot_interaction_diagram=False,
                                      frame_names_list=None,
                                      slenderness_ratios_list=None,
                                      no_of_stories_list=None,
                                      bending_axes_list=None,
                                      support_list=None,
                                      leaning_column_load_ratio_list=None):

    if len(analysis_types) < 2:
        raise ValueError(f"At least two analysis types must be provided, got {analysis_types}")

    analysis1 = analysis_types[0]

    save_folder=os.path.join("Column_Results",f"parametric{PARAMETER} vs max radial error")
    results_data = []
    theta_list = np.linspace(0, 90, 1000)

    Folder=Path(json_file_path)
    for file_path in Folder.glob("*.json"):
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
                'radius_of_gyration': r,
                PARAMETER: parameter,
                'comparison': f'{analysis1} vs {analysis2}',
                'max_positive_error': max_positive_error,
                'min_negative_error':min_negative_error
            })

    # Create DataFrame from results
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
        'max_positive_error': ':.6f',
        'min_negative_error':':.6f'
    }

    title = f'{PARAMETER} vs Radial Error ({analysis1} > Other Analyses)'

    #####################################################################
    # Plot 1: scatter plot with one color per comparison
    #####################################################################

    fig = px.scatter(results_df,
                     x=PARAMETER,
                     y='min_negative_error',
                     color='comparison',
                     hover_data=hover_data_config,
                     labels={'min_negative_error': 'Minimum Radial Error'},
                     title=title)

    fig.update_traces(marker=dict(size=6, opacity=0.9, line=dict(color="black", width=0.7)))

    #####################################################################
    # Plot 2: box plot of the spread over the sections
    #####################################################################

    # Rounded so that sections at the same slenderness fall in the same box (removes float noise)
    fig_box = px.box(results_df,
                     x=results_df[PARAMETER].round(1),
                     y='min_negative_error',
                     color='comparison',
                     labels={'x': PARAMETER, 'min_negative_error': 'Minimum Radial Error'},
                     title=title)

    fig_box.update_layout(boxmode="group")

    #####################################################################
    # Plot 3: worst section (line) and range over all sections (band)
    #####################################################################

    fig_band = go.Figure()
    colors = px.colors.qualitative.Plotly
    for i, analysis2 in enumerate(analysis_types[1:]):
        comparison_df = results_df[results_df['comparison'] == f'{analysis1} vs {analysis2}']
        x_values = comparison_df[PARAMETER].round(1)  # rounded for the same reason as in the box plot
        worst_error = comparison_df.groupby(x_values)['min_negative_error'].min()  # most negative section
        best_error = comparison_df.groupby(x_values)['min_negative_error'].max()   # closest to zero
        # Top edge of the band (invisible), then the worst-case line filled up to it
        fig_band.add_scatter(x=best_error.index, y=best_error, mode='lines', line=dict(width=0),
                             showlegend=False, hoverinfo='skip')
        fig_band.add_scatter(x=worst_error.index, y=worst_error, mode='lines+markers', fill='tonexty',
                             line=dict(color=colors[i % len(colors)], width=2.5), name=f'{analysis1} vs {analysis2}')

    fig_band.update_layout(title=title, xaxis_title=PARAMETER, yaxis_title='Minimum Radial Error',
                           legend_traceorder="normal")

    #####################################################################
    # Same style, info box and saving for all three plots
    #####################################################################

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

    # Define common base filename
    filter_text = f"{section_name}_{axis_text}_{support_text}_lambda{lambda_text}".replace(", ", "+")
    base_filename = f"{PARAMETER}_vs_min_radial_error_{analysis1}_vs_{'_'.join(analysis_types[1:])}_{filter_text}"

    figures = {"": fig, "_box": fig_box, "_band": fig_band}  # file name ending for each plot
    for suffix, figure in figures.items():
        figure.update_layout(xaxis=axis_style, yaxis=axis_style,
                             width=800, height=550,
                             plot_bgcolor="white", paper_bgcolor="white",
                             font=dict(family="Arial", size=15, color="black"),
                             title=dict(x=0.5, xanchor="center"),
                             margin=dict(l=75, r=20, t=60, b=65),
                             legend_title_text="")
        figure.add_annotation(text="<br>".join(info_lines), xref="paper", yref="paper", x=0.98, y=0.02,
                              xanchor="right", yanchor="bottom", align="left", showarrow=False,
                              bgcolor="white", bordercolor="black", borderwidth=1, borderpad=4)

        # Save as interactive HTML
        html_path = os.path.join(save_folder, f"{base_filename}{suffix}.html")
        figure.write_html(html_path)
        print(f"Interactive plot saved to: {html_path}")

        png_path = os.path.join(save_folder, f"{base_filename}{suffix}.png")
        figure.write_image(png_path, width=1000, height=600)
        print(f"Static PNG image saved to: {png_path}")
        figure.show()

    return results_df, fig

def plot_error_heatmap(x_values, errors_by_slenderness, save_path, xlabel=r'$\theta$ (degrees)', show=False):
    """Error-range bars: one horizontal bar per slenderness ratio, colored by error range along the x-axis.
    x_values must be evenly spaced (theta, or the common Δ2/Δ1 grid). Missing values (NaN) are left empty,
    so each bar only covers the x-range where that frame has data."""

    slenderness_values = sorted(errors_by_slenderness)
    error_matrix = np.array([errors_by_slenderness[s] for s in slenderness_values]) * 100
    category_colors = ['#d6604d', '#eeeeee', '#5aae61']  # error < -5 %, between -5 % and 5 %, error > 5 %
    category_labels = [r'$\varepsilon$ < -5% (unconservative)', r'$\varepsilon$ within ±5%', r'$\varepsilon$ > 5% (conservative)']
    category_bounds = [-np.inf, -5, 5, np.inf]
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

def plot_theta_vs_error_by_slenderness(json_file_path, test_analysis, benchmark_analysis='GMNIA',
                                       frame_names_list=None,
                                       slenderness_ratios_list=None,
                                       no_of_stories_list=None,
                                       bending_axes_list=None,
                                       support_list=None,
                                       leaning_column_load_ratio_list=None,
                                       theta_min_deg=0, theta_max_deg=90):

    plt.rcParams.update(SSRC_STYLE)
    theta_list = np.linspace(theta_min_deg, theta_max_deg, 181)  # only the theta range shown in the plot
    support_names = {"p": "Pinned", "f": "Fixed"}
    save_folder = os.path.join("Column_Results", "theta_vs_error_by_slenderness")

    # One plot for each (section, bending axis, stories, support, λ); inside it, the errors for each slenderness ratio
    curves = {}

    # Worst case over all selected files: the smallest error found so far for each slenderness ratio and theta
    worst_errors = {}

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
        errors = benchmark_interaction_diagram.compare_two(test_interaction_diagram, theta_list, degrees=True)

        key = (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio)
        if key not in curves:
            curves[key] = {}
        curves[key][slenderness_ratio] = errors

        # Keep the smaller error wherever this file is worse than the files read before
        if slenderness_ratio in worst_errors:
            worst_errors[slenderness_ratio] = np.minimum(worst_errors[slenderness_ratio], errors)
        else:
            worst_errors[slenderness_ratio] = np.array(errors)

    if not curves:
        raise ValueError(f"No files in '{json_file_path}' match the selected filters. Check the filter lists "
                         f"(slenderness ratios are rounded to 1 decimal, λ to 2 decimals).")

    #####################################################################
    # One plot per combination, one curve per slenderness ratio
    #####################################################################

    for (frame_name, bending_axis, no_of_stories, support, Leaning_column_load_ratio), errors_by_slenderness in curves.items():

        slenderness_values = sorted(errors_by_slenderness)

        # Folder for this case: section / bending axis / stories / λ / support
        case_folder = os.path.join(save_folder, frame_name, f"{bending_axis}_axis", f"{no_of_stories}_stories",
                                   f"lambda_{Leaning_column_load_ratio}", support_names[support])
        os.makedirs(case_folder, exist_ok=True)

        # The file name also states every detail, so each figure stays identifiable outside its folder
        base_name = (f"{frame_name}_{bending_axis}_{no_of_stories}stories_{support_names[support]}"
                     f"_lambda{Leaning_column_load_ratio}_{test_analysis}")

        #### Plot 1: one curve per slenderness ratio ####
        colors = plt.cm.viridis(np.linspace(0, 0.9, len(slenderness_values)))  # dark = stocky, light = slender

        plt.figure(figsize=SSRC_FIGURE_SIZE)

        for slenderness_ratio, color in zip(slenderness_values, colors):
            errors = errors_by_slenderness[slenderness_ratio]
            plt.plot(theta_list, np.array(errors) * 100, color=color)

        # Plot formatting
        plt.axhline(0, color='black', linewidth=1)

        # Safe region: errors above -5 %, shaded from -5 % to the top of the plot
        y_bottom, y_top = plt.ylim()
        plt.axhspan(-5, y_top, color='green', alpha=0.15, zorder=0, label=r'Safe region ($\varepsilon$ > -5%)')
        plt.ylim(y_bottom, y_top)
        plt.xlabel(r'$\theta$ (degrees)')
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
        plt.savefig(os.path.join(case_folder, f"{base_name}_theta_vs_error.png"), dpi=300, bbox_inches='tight')
        plt.close()

        #### Plot 2: heat map, one row per slenderness ratio, colored by error range ####
        plot_error_heatmap(theta_list, errors_by_slenderness, os.path.join(case_folder, f"{base_name}_theta_vs_error_heatmap.png"))

    #####################################################################
    # Worst case over all selected files
    #####################################################################

    cases = list(curves)  # every (section, bending axis, stories, support, λ) that went into the worst case
    sections = sorted({case[0] for case in cases})
    axes = sorted({case[1] for case in cases})
    stories = [str(n) for n in sorted({case[2] for case in cases})]
    supports = [support_names[s] for s in sorted({case[3] for case in cases})]
    lambdas = [f"{v:g}" for v in sorted({case[4] for case in cases})]

    worst_folder = os.path.join(save_folder, "worst_case")
    os.makedirs(worst_folder, exist_ok=True)
    worst_name = (f"worst_case_{len(sections)}sections_{'+'.join(axes)}_{'+'.join(stories)}stories_{'+'.join(supports)}"
                  f"_lambda{'+'.join(lambdas)}_{test_analysis}_theta_vs_error_heatmap.png")
    plot_error_heatmap(theta_list, worst_errors, os.path.join(worst_folder, worst_name))

    # Worst-case errors (%) as a table: one row per slenderness ratio, one column per theta (degrees)
    slenderness_values = sorted(worst_errors)
    worst_error_df = pd.DataFrame([worst_errors[s] * 100 for s in slenderness_values], index=slenderness_values, columns=theta_list)
    worst_error_df.index.name = "L/r"
    worst_error_df.columns.name = "theta_deg"

    return worst_error_df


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

def plot_theta_vs_del2_over_del1_for_all_analyses(json_file_path, cap=3, save=True, show=True):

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

def structural_parameter_vs_radial_error_multiple(json_file_path, analysis_types, PARAMETER='slenderness_ratio', plot_interaction_diagram=False,
                                      frame_names_list=None,
                                      storey_heights_list=None,
                                      no_of_stories_list=None,
                                      bending_axes_list=None,
                                      support_list=None, **kwargs):

    if len(analysis_types) < 2:
        print(analysis_types)
        raise ValueError("At least two analysis types must be provided.")

    analysis1 = analysis_types[0]

    save_folder=os.path.join("Column_Results",f"parametric{PARAMETER} vs max radial error")
    results_data = []
 
    Folder=Path(json_file_path)
    for file_path in Folder.iterdir():
        with open(file_path, "r", encoding="utf-8") as file:
            content = file.read()
        content=json.loads(content)

        #### Read structural parameters from json file ###
        frame_id = content['data']['Frame_id']
        frame_name = content['data']['column_section']['common_and_exceptions']['common'][0]  ### !!!! This works only for MFColumn Results
        bending_axis = content['data']['column_section']['common_and_exceptions']['common'][1]### !!!! This works only for MFColumn Results
        storey_height = content['data']["storey_height"][0]
        no_of_stories = len(content['data']["storey_height"])
        support = content['data']["support"]

        #### Filter for the lists if provided ####
        matches_filter = (
                        (frame_names_list is None or frame_name in frame_names_list)
                        and (storey_heights_list is None or storey_height in storey_heights_list)
                        and (no_of_stories_list is None or no_of_stories in no_of_stories_list)
                        and (bending_axes_list is None or bending_axis in bending_axes_list)
                        and (support_list is None or support in support_list)
                        )

        if not matches_filter:
            continue

        ##### Get section properties from aisc database ####
        r=(wide_flange_database[frame_name]['rx'] if bending_axis=='x' else wide_flange_database[frame_name]['ry'])* inch


        # Extract ALR values for reference analysis
        analysis1_ALR_H = content[analysis1]['Original_ALR_H']
        analysis1_ALR_V = content[analysis1]['Original_ALR_V']
    
        analysis1_interaction_diagram = InteractionDiagram2d(analysis1_ALR_H, analysis1_ALR_V)


        #####################################################################
        # Compare analysis1 with every other analysis provided
        #####################################################################

        for analysis2 in analysis_types[1:]:

            analysis2_ALR_H = content[analysis2]['Original_ALR_H']
            analysis2_ALR_V = content[analysis2]['Original_ALR_V']

            analysis2_interaction_diagram = InteractionDiagram2d(analysis2_ALR_H, analysis2_ALR_V)
            
            theta_list = np.linspace(0, 90, 1000) 
            errors = analysis1_interaction_diagram.compare_two(analysis2_interaction_diagram, theta_list, degrees=True)

            # plt.figure(figsize=(7, 6))
            # plt.plot(theta_list, errors)
            # plt.xlabel('Theta (radians)')
            # plt.ylabel('Radial Error')
            # plt.title(f'Radial Error vs Theta ({analysis1} vs {analysis2})')
            # plt.grid()
            # plt.show()

            # input()
            

            max_positive_error=np.max(errors)
            id_max_positive=np.argmax(errors)
            min_negative_error=np.min(errors)
            id_min_negative=np.argmin(errors)
            theta_min_error = theta_list[id_min_negative]
            theta_max_error = theta_list[id_max_positive]

            d_min=analysis2_interaction_diagram.radial_distance(theta_min_error, degrees=True)
            d_max=analysis1_interaction_diagram.radial_distance(theta_max_error,degrees=True)


            if plot_interaction_diagram:

                fig_interaction, ax = plt.subplots(figsize=(7, 6))
                plt.sca(ax)

                analysis1_interaction_diagram.plot('-r', label=analysis1)
                analysis2_interaction_diagram.plot('-b', label=analysis2)

                x_min=[0,d_min*np.cos(np.radians(theta_min_error))]
                y_min=[0,d_min*np.sin(np.radians(theta_min_error))]

                x_max=[0,d_max*np.cos(np.radians(theta_max_error))]
                y_max=[0,d_max*np.sin(np.radians(theta_max_error))]

                ax.plot(x_min, y_min, color='green', linestyle='--', linewidth=2, label=f'Max Unconservative Error ({min_negative_error:.4f})')

                ax.plot(x_max, y_max, color='magenta', linestyle='-.', linewidth=2, label=f'Max Conservative Error ({max_positive_error:.4f})')

                plt.legend()
                plt.title(f'Interaction Diagram for Frame {frame_id}')
                plt.xlabel('ALR_H')
                plt.ylabel('ALR_V')
                plt.grid()
                interaction_diagram_save_path=os.path.join("Column_Results/Analysis_History", f"{frame_id}")
                os.makedirs(interaction_diagram_save_path, exist_ok=True)
                plt.savefig(os.path.join(interaction_diagram_save_path, f'interaction_diagram_{frame_id}_{analysis1}_vs_{analysis2}.png'))
                plt.close()

            if PARAMETER.lower()=='slenderness_ratio':
                parameter = storey_height / r
            
            # Store data as dictionary for DataFrame
            results_data.append({
                'frame': frame_id,
                'section': frame_name,
                'axis': bending_axis,
                'stories': no_of_stories,
                'height': storey_height,
                'support': support,
                'radius_of_gyration': r,
                f'{PARAMETER}': parameter,
                'comparison': f'{analysis1} vs {analysis2}',
                'max_positive_error': max_positive_error,
                'min_negative_error':min_negative_error
            })
    
    # Create DataFrame from results
    results_df = pd.DataFrame(results_data)
    
    # Define hover data with formatting
    hover_data_config = {
        'section': True, 
        'axis': True, 
        'stories': True, 
        'height': ':.3f',
        'support': True,
        'radius_of_gyration': ':.3f',
        f'{PARAMETER}': ':.3f',
        'comparison': True,
        'max_positive_error': ':.6f',
        'min_negative_error':':.6f'
    }


    #####################################################################
    # Create one scatter plot for each comparison and combine them
    #####################################################################

    fig = None

    colors = px.colors.qualitative.Plotly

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

        # Give this comparison its own color and legend name
        for trace in temp_fig.data:
            trace.name = comparison_name
            trace.showlegend = True
            trace.marker.color = colors[i % len(colors)]

        # First comparison becomes the main figure
        if fig is None:
            fig = temp_fig

        # Add subsequent comparisons to the same figure
        else:
            for trace in temp_fig.data:
                fig.add_trace(trace)


    os.makedirs(save_folder, exist_ok=True)
    
    # Define common base filename
    base_filename = f"{PARAMETER}_vs_min_radial_error_{analysis1}_vs_{'_'.join(analysis_types[1:])}"
    
    # 1. Save as interactive HTML 
    html_path = os.path.join(save_folder, f"{base_filename}.html")
    fig.write_html(html_path)
    print(f"Interactive plot saved to: {html_path}")
    
    png_path = os.path.join(save_folder, f"{base_filename}.png")
    
    fig.write_image(png_path, width=1000, height=600) 
    print(f"Static PNG image saved to: {png_path}")
    fig.show()
    
    return results_df, fig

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
    theta_list=np.linspace(0,90,181)
    column_section_names=['W14X43','W14X120','W14X311','W14X730','W18X311','W21X62','W40X264','W40X392','W40X593']
    # column_section_names=['W14X43','W14X730''W40X392']
    plot_interaction_diagrams_for_all_analyses(json_file_path)
    #plot_interaction_diagrams_for_all_analyses_with_exit_messages(json_file_path,analysis_types=None)
    # for section in column_section_names:
    #     plot_theta_vs_error_by_slenderness(json_file_path,test_analysis='GNA',benchmark_analysis='GMNIA',frame_names_list=[section],slenderness_ratios_list=[20,30,40,50,60,70],
    #                                     no_of_stories_list=[1],bending_axes_list=['x'],support_list=['p'],leaning_column_load_ratio_list=[0],theta_min_deg=87,theta_max_deg=90)
        
    #     plot_theta_vs_error_by_slenderness(json_file_path,test_analysis='GNA',benchmark_analysis='GMNIA',frame_names_list=[section],slenderness_ratios_list=[20,30,40,50,60,70,80,90,100],
    #                                     no_of_stories_list=[1],bending_axes_list=['x'],support_list=['f'],leaning_column_load_ratio_list=[0],theta_min_deg=70,theta_max_deg=90)

    #     plot_theta_vs_error_by_slenderness(json_file_path,test_analysis='GNA',benchmark_analysis='GMNIA',frame_names_list=[section],slenderness_ratios_list=[20,30,40,50,60,70,80,90,100],
    #                                     no_of_stories_list=[1],bending_axes_list=['y'],support_list=['p'],leaning_column_load_ratio_list=[0],theta_min_deg=70,theta_max_deg=90)

    #     plot_theta_vs_error_by_slenderness(json_file_path,test_analysis='GNA',benchmark_analysis='GMNIA',frame_names_list=[section],slenderness_ratios_list=[20,30,40,50,60,70,80,90,100],
    #                                     no_of_stories_list=[1],bending_axes_list=['y'],support_list=['f'],leaning_column_load_ratio_list=[0],theta_min_deg=70,theta_max_deg=90)


    # compute_del2_over_del1(json_file_path,theta_list)

    # for section in column_section_names:
    #     plot_error_vs_del2_over_del1(json_file_path, test_analysis='GNA', cap=3,
    #                              frame_names_list=section, slenderness_ratios_list=[20,30,40,50,60,70,80,90,100],
    #                              no_of_stories_list=[1], bending_axes_list=['x'],
    #                              support_list=['p'], leaning_column_load_ratio_list=[0])
        