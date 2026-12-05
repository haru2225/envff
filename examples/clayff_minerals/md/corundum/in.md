# the force field (envff)
include system.settings
kspace_style ewald 1.0e-4
change_box all triclinic
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
write_data frames/frame_1.data
run 4000
write_data frames/frame_2.data
run 4000
write_data frames/frame_3.data
run 4000
write_data frames/frame_4.data
run 4000
write_data frames/frame_5.data
write_data final.data
