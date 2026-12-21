from MFColumn2D import MFColumn_2D
from Columns_config import Frame_Info
from Analysis_config import Analysis_Info
from Materials_config import Material_Info
import os
import opsvis as opsv 
from helpers import get_storey_height_list_for_a_section, Steel_Material,convert_dict_items_to_class_attributes,check_and_create_new_entries_in_column_config_file,save_analysis_history_figures
from helpers import load_wind_dirn_data,ensure_frame_entry_exists,save_wind_dirn_data
import matplotlib.pyplot as plt


json_wind_dirn_path="wind_load_dirn_data.json"


column_section_name='W8X31'
slenderness_ratios=45
bending_axes='x'
story_heights=get_storey_height_list_for_a_section(column_section_name,bending_axes,slenderness_ratios)
no_of_stories=1
support='f'
Analysis_type='GNA'
Material='50_ksi'  # Options: '36_ksi', '50_ksi'
Leaning_column_load_ratio=1
use_tau_b=True    # True: repeats the analysis until tau_b (AISC Direct Analysis) converges. Use it with a design analysis (GNA, GNA_NL), not GMNIA

'''
This function writes a new entry in the Frame_info dictionary in column_config.py if the entry does not already exist.
 To check, change the parameters and see a new entry made inside the file. This entry is later pulled as frame info for making 
 a MFColulmn_2D object. Other parameters related to the frame details (like floor load, roof load etc.) that are not passed to 
 the function are assigned default values.
 '''

frame_name=check_and_create_new_entries_in_column_config_file(column_section_name=column_section_name,
                                                              story_height=story_heights,
                                                              no_of_stories=no_of_stories,
                                                              bending_axes=bending_axes,
                                                              Material_type=Material,
                                                              Leaning_column=True,
                                                              Floor_to_Roof_load_ratio=1,
                                                              Leaning_Column_load_ratio=Leaning_column_load_ratio,
                                                              support=support,)



'''
This chunk reads the parameters of the column from the Columns_config.py. You can check by printing some attributes of Frame_details.
This will print the values that we have in the Frame_info dictionary
'''
frame_key=str( frame_name)
Frame_dict=Frame_Info[frame_key]
Frame_details=convert_dict_items_to_class_attributes(Frame_dict)



'''
This chunk reads the details of the analysis form Analysis_config.py. You can check by printing some attributes of Analysis_details.
This will print the values that we have in the Frame_info dictionary
'''
Analysis_dict=Analysis_Info[str(Analysis_type)]
Analysis_details=convert_dict_items_to_class_attributes(Analysis_dict)


'''
This chunk reads the details of the material form Materials_config.py.
'''
Material_dict=Material_Info[str(Material)]
Material_details=convert_dict_items_to_class_attributes(Material_dict)
Steel=Steel_Material(mat_tag=2,E=Material_details.E,Fy=Material_details.Fy)



'''
This chunk checks if the lateral/wind loading direction (left or right) for the given frame details has already been reported from an OpenSees
analysis,
if yes, it reads the wind load dirn
else, it assigns None to wind load dirn
'''
wind_data=load_wind_dirn_data(json_wind_dirn_path=json_wind_dirn_path)
wind_data=ensure_frame_entry_exists(frame_key=frame_key,data=wind_data,json_wind_dirn_path=json_wind_dirn_path)
wind_load_dirn=wind_data[frame_key]["wind_load_dirn"]
initial_out_of_straightness_dirn=wind_data[frame_key]["initial_out_of_straightness_dirn"]
print(wind_load_dirn)
print(initial_out_of_straightness_dirn)
input()


'''
Making a MFColumn_2D object from the Frame_details, Analysis_details, Material_details read from the corresponding files.
'''
Frame=MFColumn_2D(Frame_details.story_height, Frame_details.column_no_of_ele,
                    column_section=Frame_details.column_section,
                    support=Frame_details.support,
                    D_floor_intensity=Frame_details.D_floor_intensity,
                    D_roof_intensity=Frame_details.D_roof_intensity,
                    L_floor_intensity=Frame_details.L_floor_intensity,
                    L_roof_intensity=Frame_details.L_roof_intensity,
                    Base_Wind_load=Frame_details.Base_Wind_load,
                    load_combination_multipliers=Frame_details.load_comb_multipliers,
                    Frame_id=Frame_details.Frame_id,
                    Material_obj=Steel,
                    Steel_Grade=Frame_details.Material_type,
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
                    nip=5,
                    mat_type='Steel01',
                    wind_load_dirn=wind_load_dirn,
                    initial_out_of_straightness_dirn=initial_out_of_straightness_dirn,
                    Leaning_column=Frame_details.Leaning_column,
                    Leaning_column_offset=Frame_details.Leaning_column_offset,
                    Leaning_column_floor_load=Frame_details.Leaning_column_floor_load,
                    Leaning_column_roof_load=Frame_details.Leaning_column_roof_load,
                    floor_nodes_free=False,
                    wind_load_same_for_all_h=False)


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
Frame.plot_model()
opsv.plot_model()
opsv.plot_load()
plt.show()


vertical_load_scale=1
lateral_load_scale=0
tolerance=1e-6
iterations=10
control_dir='V'
proportional_or_not='proportional_limit_point' 
'''
This is to compare the results with a vertical pushover vs a lateral pushover
'''
'''
This line makes a new folder with a name 'frame_name' inside 'Column_Results'
'''
analysis_folder = os.path.join('Column_Results', frame_name, Analysis_type,control_dir)
os.makedirs(analysis_folder, exist_ok=True)


analysis_settings=dict(target_disp=1,steps=1000,plot_defo=False,num_steps_LCA=50,
                       analysis=proportional_or_not,
                       vertical_load_scale=vertical_load_scale,
                       lateral_load_scale=lateral_load_scale,
                       control_dir=control_dir,try_smaller_steps=False,
                       live_plot=False,tolerance=tolerance,iterations=iterations)

if use_tau_b:
    print('running with tau_b idea')
    results,fail_during_LCA,tau_b=Frame.run_displacement_controlled_analysis_with_converged_tau_b(**analysis_settings)
    print('Converged tau_b of each member:', tau_b)
else:
    results,fail_during_LCA =Frame.run_displacement_controlled_analysis(**analysis_settings)

print('Maximum load ratio at limit point:', results.maximum_load_ratio_at_limit_point)


# fig, ax = plt.subplots(figsize=(10, 6))
# opsv.plot_model(
#     node_labels=False,
#     element_labels=False,
#     node_supports=True,
#     ax=ax
# )

# ax.set_aspect("equal")
# plt.show(block=True)


save_analysis_history_figures(
    parent_folder=analysis_folder,
    results=results,
    frame_name=frame_name,
    analysis_type=Analysis_type,
    ALR_H=lateral_load_scale,
    ALR_V=vertical_load_scale,
    tolerance=tolerance,
    iterations=iterations,
    control_dir=control_dir,
)

# if proportional_or_not=='proportional_limit_point':

#     del2_over_del1=Frame.get_del2_over_del1(vertical_load_scale=results.maximum_load_ratio_at_limit_point*vertical_load_scale,
#                                             lateral_load_scale=results.maximum_load_ratio_at_limit_point*lateral_load_scale+0.5)


# elif proportional_or_not=='non_proportional_limit_point':
#     del2_over_del1=Frame.get_del2_over_del1(vertical_load_scale=vertical_load_scale,
#                                             lateral_load_scale=results.maximum_load_ratio_at_limit_point*lateral_load_scale+5)