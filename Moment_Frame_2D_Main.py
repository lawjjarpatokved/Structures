import numpy as np
import math as math
import pandas as pd
import openseespy.opensees as ops
import os
import opsvis as opsv
from Structures_2D import Structures_2D
from libdenavit.OpenSees.plotting import *
from libdenavit.OpenSees.get_fiber_data import *
from helpers import *
from math import pi, ceil
from libdenavit.section.wide_flange import *
from libdenavit.OpenSees import AnalysisResults
from libdenavit import find_limit_point_in_list, interpolate_list
import copy
import matplotlib.cm as color
from matplotlib.colors import Normalize
from matplotlib.animation import FuncAnimation
import inspect

# #################################################
# density_of_steel=7850*kg/(m**3)
# g=9.81*m/(sec**2)
# E=29000*ksi
# G=77221*Mpa
# Fy=36*ksi
# Hk = 0.001*E           # Kinematic hardening modulus

# class Steel_Material:
#     def __init__(self,mat_tag,E,Fy,G,Hk,density):
#         self.mat_tag=mat_tag
#         self.E=E
#         self.Fy=Fy
#         self.G=G
#         self.Hk=Hk
#         self.density=density
#         self.b=Hk / (E + Hk) 

class Moment_Frame_2D(Structures_2D):

    print_ops_status=True

    def __init__(self,width_of_bay,storey_height,
                no_of_elements_column, no_of_elements_beam,
                 beam_section,column_section,load_combination_multipliers,Frame_id,Material_obj,
                 **kwargs):
        

        super().__init__(width_of_bay,storey_height,
                no_of_elements_column, no_of_elements_beam,
                 beam_section,column_section,load_combination_multipliers,Frame_id,Material_obj,
                 **kwargs)


    def axis_i_floor_load(self, i):
        if i == 1:
            return [self.bay_i_floor_load(i)[0] * 0.5]
        elif i == (self.no_of_bays + 1):
            return [self.bay_i_floor_load(i - 1)[0] * 0.5]
        else:
            return [(self.bay_i_floor_load(i - 1)[0] + self.bay_i_floor_load(i)[0]) * 0.5]

    def axis_i_roof_load(self, i):
        if i == 1:
            return [self.bay_i_roof_load(i)[0] * 0.5]
        elif i == (self.no_of_bays + 1):
            return [self.bay_i_roof_load(i - 1)[0] * 0.5]
        else:
            return [(self.bay_i_roof_load(i - 1)[0] + self.bay_i_roof_load(i)[0]) * 0.5]

    def floor_notional_load(self):
        #@todo add the contribution of leaning column loads to the notional loads
        raise NotImplementedError("Notional loads do not include the leaning column floor for moment frames") 
        return (((self.D_multiplier*self.D_floor_intensity)+(self.L_multiplier*self.L_floor_intensity))*sum(self.bay_width))*0.002

    def roof_notional_load(self):
        #@todo add the contribution of leaning column loads to the notional loads
        raise NotImplementedError("Notional loads do not include the leaning column load for moment frames") 
        return (((self.D_multiplier*self.D_roof_intensity)+(self.L_r_multiplier*self.L_roof_intensity))*sum(self.bay_width))*0.002


                # Control node for lateral deflection
    def get_control_node_and_dof(self,control_dir='L'):
        if control_dir=='L':
            control_direction='lateral'
            control_node = self.axis_i_roof_nodes(1)[0]   
            control_dof = 1  # horizontal displacement
        # Control node for vertical deflection of beam node
        else:
            control_direction='vertical'
            longest_bay = self.bay_width.index(max(self.bay_width))  ### this is done because in assymetric frames, the shorter beams may be pushed upward in gravity loading.
            roof_nodes = self.bay_i_internal_roof_nodes(longest_bay)
            control_node = roof_nodes[len(roof_nodes)//2]
            control_dof = 2  # vertical displacement
        return control_node,control_dof 