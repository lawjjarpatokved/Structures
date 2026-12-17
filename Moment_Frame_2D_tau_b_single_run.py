from Moment_Frame_2D_Main import Moment_Frame_2D
from Frames_config import Frame_Info
from Analysis_config import Analysis_Info
from Materials_config import Material_Info
import os
import opsvis as opsv
from helpers import convert_dict_items_to_class_attributes, Steel_Material, save_analysis_history_figures
from helpers import load_wind_dirn_data, ensure_frame_entry_exists, save_wind_dirn_data
from libdenavit.OpenSees.get_fiber_data import *
import matplotlib.pyplot as plt


json_wind_dirn_path="wind_load_dirn_data.json"


Frame_number='9'
Analysis_type='GNA'
Material='50_ksi'  # Options: '36_ksi', '50_ksi'
use_tau_b=True     # True: repeats the analysis until tau_b (AISC Direct Analysis) converges. Use it with a design analysis (GNA, GNA_NL), not GMNIA


'''
This chunk reads the details of the frame from Frames_config.py.
'''
frame_key=f'Frame_{Frame_number}'
Frame_dict=Frame_Info[str(Frame_number)]
Frame_details=convert_dict_items_to_class_attributes(Frame_dict)


'''
This chunk reads the details of the analysis from Analysis_config.py.
'''
Analysis_dict=Analysis_Info[str(Analysis_type)]
Analysis_details=convert_dict_items_to_class_attributes(Analysis_dict)


'''
This chunk reads the details of the material from Materials_config.py.
'''
Material_dict=Material_Info[str(Material)]
Material_details=convert_dict_items_to_class_attributes(Material_dict)
Steel=Steel_Material(mat_tag=2,E=Material_details.E,Fy=Material_details.Fy)    # not 1: material tag 1 is used by the leaning column


'''
This chunk checks if the lateral/wind loading direction and the initial out of straightness direction of this frame
have already been found from an OpenSees analysis. If not, they are None here and are found after making the frame.
'''
wind_data=load_wind_dirn_data(json_wind_dirn_path=json_wind_dirn_path)
wind_data=ensure_frame_entry_exists(frame_key=frame_key,data=wind_data,json_wind_dirn_path=json_wind_dirn_path)
wind_load_dirn=wind_data[frame_key]["wind_load_dirn"]
initial_out_of_straightness_dirn=wind_data[frame_key]["initial_out_of_straightness_dirn"]


'''
Making a Moment_Frame_2D object from the Frame_details, Analysis_details, Material_details read from the corresponding files.
'''
Frame=Moment_Frame_2D(Frame_details.bay_width, Frame_details.story_height, Frame_details.column_no_of_ele, Frame_details.beam_no_of_ele,
                    beam_section=Frame_details.beam_section,
                    column_section=Frame_details.column_section,
                    load_combination_multipliers=Frame_details.load_comb_multipliers,
                    Frame_id=str(Frame_details.Frame_id),     # used as a folder name
                    Material_obj=Steel,
                    Steel_Grade=Material,
                    support=Frame_details.support,
                    D_floor_intensity=Frame_details.D_floor_intensity,
                    D_roof_intensity=Frame_details.D_roof_intensity,
                    L_floor_intensity=Frame_details.L_floor_intensity,
                    L_roof_intensity=Frame_details.L_roof_intensity,
                    Base_Wind_load=Frame_details.Base_Wind_load,
                    Wall_load=Frame_details.Wall_load,
                    Residual_Stress=Analysis_details.Residual_Stress,
                    Elastic_analysis=Analysis_details.Elastic_analysis,
                    Second_order_effects=Analysis_details.Second_order_effects,
                    stiffness_reduction=Analysis_details.stiffness_reduction,
                    strength_reduction=Analysis_details.strength_reduction,
                    Notional_load=Analysis_details.Notional_load,
                    Geometric_Imperfection=Analysis_details.Geometric_Imperfection,
                    P_M_M_interaction_limit=Analysis_details.P_M_M_interaction_limit,
                    geometric_imperfection_ratio=Frame_details.geometric_imperfection_ratio,
                    initial_out_of_straightness_ratio=Frame_details.initial_out_of_straightness_ratio,
                    nip=3,
                    mat_type='Steel01',
                    wind_load_dirn=wind_load_dirn,
                    initial_out_of_straightness_dirn=initial_out_of_straightness_dirn,
                    Leaning_column=Frame_details.Leaning_column,
                    Leaning_column_offset=Frame_details.Leaning_column_offset,
                    Leaning_column_floor_load=Frame_details.Leaning_column_floor_load,
                    Leaning_column_roof_load=Frame_details.Leaning_column_roof_load)


if Frame.wind_load_dirn is None:
        calculated_wind_load_dirn=Frame.get_lateral_loading_direction()
        wind_data[frame_key]["wind_load_dirn"]=calculated_wind_load_dirn
        wind_data[frame_key]["wind_load_dirn_source"] = "analysis"
        save_wind_dirn_data(data=wind_data,json_wind_dirn_path=json_wind_dirn_path)

if Frame.initial_out_of_straightness_dirn is None:
        calculated_initial_out_of_straightness_dirn=Frame.get_initial_out_of_straightness_direction()
        wind_data[frame_key]["initial_out_of_straightness_dirn"]=calculated_initial_out_of_straightness_dirn
        wind_data[frame_key]["initial_out_of_straightness_dirn_source"] = "analysis"
        save_wind_dirn_data(data=wind_data,json_wind_dirn_path=json_wind_dirn_path)

print('Wind load direction:', Frame.wind_load_dirn)
print('Initial out of straightness direction:', Frame.initial_out_of_straightness_dirn)


Frame.generate_Nodes_and_Element_Connectivity()

print('Main_Nodes', Frame.Main_Nodes)
print('NODES_TO_FIX', Frame.NODES_TO_FIX)
print('main_nodes_except_base', Frame.main_nodes_except_base)
print('column_intermediate_nodes', Frame.column_intermediate_nodes)
print('column_connectivity', Frame.column_connectivity)
print('beam_intermediate_nodes', Frame.beam_intermediate_nodes)
print('beam_connectivity', Frame.beam_connectivity)
print('beam_nodes', Frame.beam_nodes)
print('all_nodes', Frame.all_nodes)
if Frame.Leaning_column:
    print('Leaning_Nodes', Frame.Leaning_Nodes)
    print('leaning_column_connectivity', Frame.leaning_column_connectivity)
    print('leaning_column_and_frame_beam_connectivity', Frame.leaning_column_and_frame_beam_connectivity)
print('sorted_column_connectivity', Frame.sorted_column_connectivity)
print('column_member_list', Frame.column_member_list)
print('sorted_beam_connectivity', Frame.sorted_beam_connectivity)
print('beam_member_list', Frame.beam_member_list)
print('sorted_element_connectivity', Frame.sorted_element_connectivity)
print('member_list', Frame.member_list)

Frame.create_distorted_nodes_and_element_connectivity()
Frame.build_ops_model()
# print(Frame.sections)
# Frame.plot_all_fiber_section_in_the_model()

Frame.plot_model()
opsv.plot_model()
opsv.plot_load()
plt.show()


vertical_load_scale=1
lateral_load_scale=1
tolerance=1e-6
iterations=10
control_dir='L'
proportional_or_not='non_proportional_limit_point'

analysis_folder = os.path.join('Frame_Results', frame_key, Analysis_type, control_dir)
os.makedirs(analysis_folder, exist_ok=True)

analysis_settings=dict(target_disp=1, steps=100000, plot_defo=False,
                       analysis=proportional_or_not,
                       vertical_load_scale=vertical_load_scale,
                       lateral_load_scale=lateral_load_scale,
                       control_dir=control_dir,
                       tolerance=tolerance, iterations=iterations)

if use_tau_b:
    print('running with tau_b idea')
    results,fail_during_LCA,tau_b=Frame.run_with_converged_tau_b(**analysis_settings)
    print('Converged tau_b of each member:', tau_b)
else:
    results,fail_during_LCA=Frame.run_displacement_controlled_analysis(**analysis_settings)

print('Maximum load ratio at limit point:', results.maximum_load_ratio_at_limit_point)
Frame.plot_deformed_shape()
# Frame.save_moments_by_member()
# Frame.display_node_coords()


save_analysis_history_figures(
    parent_folder=analysis_folder,
    results=results,
    frame_name=frame_key,
    analysis_type=Analysis_type,
    ALR_H=lateral_load_scale,
    ALR_V=vertical_load_scale,
    tolerance=tolerance,
    iterations=iterations,
    control_dir=control_dir,
)