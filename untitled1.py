#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Oct 13 15:27:19 2026

@author: apdcam
"""

import flap
import os
from matplotlib import pyplot as plt

folder = "/home/apdcam/repos/flap_modules/flap_spade/recon/"
# filename = "20261006.044_1_autosave.hdf5"
filename2 = "20261015.065_4.499999999990623e-06-10.9179945_light_recon_1792495196996.hdf5"

# data = flap.load(os.path.join(folder, filename))
data2 = flap.load(os.path.join(folder, filename2))

# index = 100
# plt.subplot(2,1,1)
# plt.plot(data.data[:,index])
# plt.pcolormesh(data.data)
# plt.title(f"{data.get_coordinate_object('Time').values[index]}")
# plt.subplot(2,1,2)
# plt.plot(data2.data[index,:])

plt.figure()
plt.pcolormesh(data2.data[::1000,:])