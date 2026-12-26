from MFColumn2D import MFColumn_2D 
from Analysis_config import Analysis_Info
from Materials_config import Material_Info
from helpers import Steel_Material,save_analysis_history_figures,wide_flange_database,inch
import os
import matplotlib.pyplot as plt


Frame_id= "Trial_MFColumn_2D_2"
column_section_name='W40X392'
bending_axes='x'
slenderness_ratio=40
no_of_stories=7
support='p'
Material='50_ksi'  # Options: '36_ksi', '50_ksi'
Analysis_type='GMNIA'    ###@verify DAM has been added to analysis config
wind_load_dirn='left'
initial_out_of_straightness_dirn = 'left'


'''
This chunk reads the details of the analysis form Analysis_config.py. You can check by printing some attributes of Analysis_details.
This will print the values that we have in the Frame_info dictionary
'''
Analysis_dict=Analysis_Info[str(Analysis_type)]

'''
This chunk reads the details of the material form Materials_config.py.
'''
Material_dict=Material_Info[str(Material)]
Steel=Steel_Material(mat_tag=2,E=Material_dict['E'],Fy=Material_dict['Fy'])

'''
Story height from the slenderness ratio, the same way as check_and_create_new_entries_in_column_config_file in helpers.py
'''
r = wide_flange_database[column_section_name]["rx" if bending_axes == 'x' else "ry"] * inch
story_height = round(float(slenderness_ratio * r), 3)

details_dict = {
    "storey_height": [story_height]*no_of_stories,
    "no_of_elements_column": 8,
    "column_section": {
        "common_and_exceptions": {
            "common": (column_section_name, bending_axes)
        }
    },
    "load_combination_multipliers": [1, 0, 0, 1],
    "Frame_id": Frame_id,
    "Material_obj": Steel,
    "Steel_Grade": Material,
    "support": support,
    "D_floor_intensity": 1000.0,
    "D_roof_intensity": 1000.0,
    "L_floor_intensity": 0.0,
    "L_roof_intensity": 0.0,
    "Base_Wind_load": 1000.0,
    "Residual_Stress": Analysis_dict["Residual_Stress"],
    "Elastic_analysis": Analysis_dict["Elastic_analysis"],
    "Second_order_effects": Analysis_dict["Second_order_effects"],
    "stiffness_reduction": Analysis_dict["stiffness_reduction"],
    "strength_reduction": Analysis_dict["strength_reduction"],
    "Notional_load": Analysis_dict["Notional_load"],
    "Geometric_Imperfection": Analysis_dict["Geometric_Imperfection"],
    "P_M_M_interaction_limit":Analysis_dict["P_M_M_interaction_limit"],
    "use_tau_b":Analysis_dict["use_tau_b"],
    "geometric_imperfection_ratio": 0.002,
    "initial_out_of_straightness_ratio": 0.001,
    "nip": 5,
    "mat_type": "Steel01",
    "wind_load_dirn": wind_load_dirn,
    "initial_out_of_straightness_dirn": initial_out_of_straightness_dirn,
    "Leaning_column": True,
    "Leaning_column_offset": 10,
    "Leaning_column_floor_load": 2000,
    "Leaning_column_roof_load": 2000,
    "floor_nodes_free": False,
    "wind_load_same_for_all_h": False,
}

# Create MFColumn_2D Object
Frame=MFColumn_2D.from_dict(details_dict=details_dict)
Frame.generate_Nodes_and_Element_Connectivity()
Frame.create_distorted_nodes_and_element_connectivity()
Frame.build_ops_model()
Frame.plot_model()
plt.show()
# Check of the applied loads: full vertical load, no wind
drift, check_results, _ = Frame.run_load_controlled_anlaysis(vertical_load_scale=1, lateral_load_scale=1, num_steps_LCA=10)
print('Load factor reached:', check_results.load_ratio[-1])                      # should be 1.0
print('Main column vertical reaction:', check_results.vertical_reaction[-1])     # should be 1000 x number of stories
Frame.save_ops_model_to_json()
input()
Frame.build_ops_model()   # rebuild a clean model for the analysis that follows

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
analysis_folder = os.path.join('Column_Results', Frame_id, Analysis_type,control_dir)
os.makedirs(analysis_folder, exist_ok=True)
analysis_settings=dict(target_disp=1,steps=100000,plot_defo=False,num_steps_LCA=50,
                       analysis=proportional_or_not,
                       vertical_load_scale=vertical_load_scale,
                       lateral_load_scale=lateral_load_scale,
                       control_dir=control_dir,try_smaller_steps=False,
                       live_plot=False,tolerance=tolerance,iterations=iterations)

if Frame.use_tau_b:
    print('running with tau_b idea')
    results,fail_during_LCA,tau_b=Frame.run_displacement_controlled_analysis_with_converged_tau_b(**analysis_settings)
    print('Converged tau_b of each member:', tau_b)
else:
    results,fail_during_LCA =Frame.run_displacement_controlled_analysis(**analysis_settings)


save_analysis_history_figures(
    parent_folder=analysis_folder,
    results=results,
    frame_name=Frame_id,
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
      