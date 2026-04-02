#%%
import numpy as np
import pandas as pd

import argparse

import matplotlib.pyplot as plt


input_file = '/Users/adamgriffiths/Documents/PHD/useful_scripts/data/prof_extra_6556.data'

struc_new = pd.read_fwf(input_file,skiprows=5,header=0,sep='\s+',infer_nrows=1000)

Ye = struc_new['ye'].values

Mr = struc_new['mass'].values


plt.plot(Mr,Ye)
plt.xlim(1.8,1.9)


si28 = struc_new['si28'].values

plt.plot(Mr,si28)
