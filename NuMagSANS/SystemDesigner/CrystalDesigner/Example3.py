from .CrystalPlot import scatter_plot_crystal
from .CrystalTemplates import spinel_sphere_crystal

crystal = spinel_sphere_crystal(a=0.835,
                                R=4.96,
                                u=0.25, 
                                atomtype_A="Fe_A", 
                                atomtype_B="Fe_B", 
                                atomtype_O="O")

scatter_plot_crystal(crystal, "Maghemite Spinel Crystal with Spherical Cut")
