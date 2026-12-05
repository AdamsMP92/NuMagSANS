from .AssemblyBaseAnalyzer import (
    analyze_assembly_base_dataset,
    write_parameter_table,
)
from .AssemblyBasePlot import plot_parameter_distributions
from .AssemblyBaseTemplates import write_spinel_sphere_base

# Generate one spherical spinel crystal using the radius from Disch et al.
# (2012, New Journal of Physics 14, 013025).
OUTPUT_DIR = "AssemblyExample3"

summary = write_spinel_sphere_base(
    R_mean=4.96,
    R_std=0.0,
    a=0.835,
    u=0.25,
    atomtype_A="Fe_A",
    atomtype_B="Fe_B",
    atomtype_O="O",
    n_objects=1,
    output_dir=OUTPUT_DIR,
    name="Disch maghemite sphere",
)

analysis = analyze_assembly_base_dataset(OUTPUT_DIR)

parameter_table_path = write_parameter_table(
    analysis,
    f"{OUTPUT_DIR}/RealSpaceData/parameter_table.csv",
)

plot_path = f"{OUTPUT_DIR}/RealSpaceData/parameter_distributions.png"
plot_parameter_distributions(
    analysis,
    output_path=plot_path,
    bins=20,
)
