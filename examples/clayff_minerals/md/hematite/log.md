LAMMPS (22 Jul 2025 - Update 5)
# the force field (envff)
include system.settings
# envff settings: library clayff (R. T. Cygan, J.-J. Liang, A. G. Kalinichev, J. Phys. Chem. B 108, 1255 (2004)); types and charges in system.data from the references of the library
units real
atom_style full
boundary p p p
pair_style lj/cut/coul/long 10.0
pair_modify mix arithmetic tail no
bond_style harmonic
angle_style harmonic
special_bonds lj/coul 0.0 0.0 0.0
read_data system.data
Reading data file ...
  triclinic box = (0 0 0) to (15.275681 14.463335 12.600817) with tilt (-7.6376448 -7.6344329 4.0351975)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  270 atoms
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     0 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.003 seconds
pair_coeff 1 1 9.0298e-06 4.906179241  # feo
pair_coeff 2 2 0.1554 3.165541325  # ob
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  triclinic box = (0 0 0) to (15.275681 14.463335 12.600817) with tilt (-7.6376448 -7.6344329 4.0351975)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28440519
  estimated absolute RMS force accuracy = 0.035928243
  estimated relative force accuracy = 0.00010819684
  KSpace vectors: actual max1d max3d = 183 7 1687
                  kxmax kymax kzmax  = 4 5 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 6 4 3
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 19.4 | 19.4 | 19.4 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              814047.64     -48227.066      0             -48227.066      2783.9903      5.1433718      15.275681      14.463335      12.600817    
       172   0              88.943706     -51789.174      0             -51789.174      3563.1192      4.0186973      16.690034      15.515892      13.759302    
Loop time of 0.480361 on 1 procs for 172 steps with 270 atoms

98.9% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -48227.0664523642  -51789.1469602554  -51789.1628852179
  Force two-norm initial, final = 57902.141 98.075352
  Force max component initial, final = 36727.847 58.663956
  Final line search alpha, max atom move = 9.7679453e-07 5.7302631e-05
  Iterations, force evaluations = 172 180

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.35163    | 0.35163    | 0.35163    |   0.0 | 73.20
Bond    | 4.0464e-05 | 4.0464e-05 | 4.0464e-05 |   0.0 |  0.01
Kspace  | 0.079217   | 0.079217   | 0.079217   |   0.0 | 16.49
Neigh   | 0.025098   | 0.025098   | 0.025098   |   0.0 |  5.22
Comm    | 0.0053882  | 0.0053882  | 0.0053882  |   0.0 |  1.12
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.01898    |            |       |  3.95

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5106 ave        5106 max        5106 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          73980 ave       73980 max       73980 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 73980
Ave neighs/atom = 274
Ave special neighs/atom = 0
Neighbor list builds = 4
Dangerous builds = 0
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28222784
  estimated absolute RMS force accuracy = 0.036153013
  estimated relative force accuracy = 0.00010887372
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.28 | 18.28 | 18.28 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            3205.4077     -51788.887      240.55137     -51548.335      3563.1192      4.0186973      16.690034      15.515892      13.759302    
      1000   295.52731      17980.366     -51539.341      236.965       -51302.376      3563.1192      4.0186973      16.690034      15.515892      13.759302    
      2000   295.3083       16230.029     -51569.337      236.78939     -51332.547      3563.1192      4.0186973      16.690034      15.515892      13.759302    
      3000   277.64312      18006.973     -51545.585      222.62478     -51322.96       3563.1192      4.0186973      16.690034      15.515892      13.759302    
      4000   312.54721      17134.936     -51553.929      250.6122      -51303.317      3563.1192      4.0186973      16.690034      15.515892      13.759302    
Loop time of 1021.07 on 1 procs for 4000 steps with 270 atoms

Performance: 0.169 ns/day, 141.815 hours/ns, 3.917 timesteps/s, 1.058 katom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1019.3     | 1019.3     | 1019.3     |   0.0 | 99.82
Bond    | 0.00059129 | 0.00059129 | 0.00059129 |   0.0 |  0.00
Kspace  | 1.6734     | 1.6734     | 1.6734     |   0.0 |  0.16
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.099015   | 0.099015   | 0.099015   |   0.0 |  0.01
Output  | 6.0666e-05 | 6.0666e-05 | 6.0666e-05 |   0.0 |  0.00
Modify  | 0.018753   | 0.018753   | 0.018753   |   0.0 |  0.00
Other   |            | 0.01186    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4978 ave        4978 max        4978 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          74520 ave       74520 max       74520 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 74520
Ave neighs/atom = 276
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28222784
  estimated absolute RMS force accuracy = 0.036153013
  estimated relative force accuracy = 0.00010887372
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.29 | 18.29 | 18.29 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   312.54721      17134.936     -51553.929      250.6122      -51303.317      3563.1192      4.0186973      16.690034      15.515892      13.759302    
      5000   314.02883      7267.4723     -51554.843      251.80022     -51303.042      3590.5342      3.9880131      16.742164      15.562625      13.780489    
      6000   327.14696     -2094.7549     -51545.016      262.31883     -51282.697      3618.3884      3.9573136      16.814748      15.586063      13.806653    
      7000   308.87746     -9832.9772     -51526.264      247.66965     -51278.594      3642.3193      3.9313131      16.818522      15.634994      13.851362    
      8000   313.46005     -8288.374      -51518.617      251.34415     -51267.273      3637.5423      3.9364758      16.843066      15.605441      13.839196    
Loop time of 1939.46 on 1 procs for 4000 steps with 270 atoms

Performance: 0.089 ns/day, 269.369 hours/ns, 2.062 timesteps/s, 556.857 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 922.92     | 922.92     | 922.92     |   0.0 | 47.59
Bond    | 0.00089042 | 0.00089042 | 0.00089042 |   0.0 |  0.00
Kspace  | 1016.4     | 1016.4     | 1016.4     |   0.0 | 52.40
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.075042   | 0.075042   | 0.075042   |   0.0 |  0.00
Output  | 5.2292e-05 | 5.2292e-05 | 5.2292e-05 |   0.0 |  0.00
Modify  | 0.073673   | 0.073673   | 0.073673   |   0.0 |  0.00
Other   |            | 0.02055    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5057 ave        5057 max        5057 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          74143 ave       74143 max       74143 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 74143
Ave neighs/atom = 274.6037
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28204467
  estimated absolute RMS force accuracy = 0.036626003
  estimated relative force accuracy = 0.00011029812
  KSpace vectors: actual max1d max3d = 198 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28204467
  estimated absolute RMS force accuracy = 0.036626003
  estimated relative force accuracy = 0.00011029812
  KSpace vectors: actual max1d max3d = 198 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.29 | 18.29 | 18.29 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   313.46005     -8286.4626     -51518.599      251.34415     -51267.254      3637.5423      3.9364758      16.843066      15.605441      13.839196    
      9000   279.66621      4019.1091     -51534.624      224.24697     -51310.377      3600.2588      3.9772411      16.769899      15.57396       13.784919    
     10000   292.43421      11907.169     -51543.874      234.48483     -51309.389      3577.6721      4.0023505      16.67431       15.540911      13.806265    
     11000   304.50505      3326.5495     -51529.033      244.16369     -51284.869      3606.1205      3.9707762      16.814435      15.562721      13.780736    
     12000   298.08386     -8180.4239     -51514.402      239.01494     -51275.387      3638.1888      3.9357763      16.817174      15.628934      13.842128    
Loop time of 1014.17 on 1 procs for 4000 steps with 270 atoms

Performance: 0.170 ns/day, 140.858 hours/ns, 3.944 timesteps/s, 1.065 katom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1012.6     | 1012.6     | 1012.6     |   0.0 | 99.85
Bond    | 0.00068019 | 0.00068019 | 0.00068019 |   0.0 |  0.00
Kspace  | 1.3727     | 1.3727     | 1.3727     |   0.0 |  0.14
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.070981   | 0.070981   | 0.070981   |   0.0 |  0.01
Output  | 5.2335e-05 | 5.2335e-05 | 5.2335e-05 |   0.0 |  0.00
Modify  | 0.071556   | 0.071556   | 0.071556   |   0.0 |  0.01
Other   |            | 0.01165    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4978 ave        4978 max        4978 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          72315 ave       72315 max       72315 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 72315
Ave neighs/atom = 267.83333
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2820431
  estimated absolute RMS force accuracy = 0.03677558
  estimated relative force accuracy = 0.00011074857
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2820431
  estimated absolute RMS force accuracy = 0.03677558
  estimated relative force accuracy = 0.00011074857
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.29 | 18.29 | 18.29 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   298.08386     -8180.4084     -51514.402      239.01494     -51275.387      3638.1888      3.9357763      16.817174      15.628934      13.842128    
     13000   293.6722      -8990.2688     -51526.838      235.4775      -51291.361      3637.1155      3.9369378      16.775394      15.621607      13.879015    
     14000   287.89771     -3156.664      -51543.654      230.8473      -51312.807      3617.0776      3.9587476      16.826438      15.621407      13.760857    
     15000   300.87658      3340.1265     -51551.37       241.25424     -51310.116      3602.2584      3.9750334      16.718672      15.586958      13.8233      
     16000   304.62658      6704.2694     -51526.025      244.26113     -51281.764      3595.3935      3.9826232      16.763281      15.536228      13.805172    
Loop time of 1075.74 on 1 procs for 4000 steps with 270 atoms

Performance: 0.161 ns/day, 149.408 hours/ns, 3.718 timesteps/s, 1.004 katom-step/s
0.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1074.2     | 1074.2     | 1074.2     |   0.0 | 99.86
Bond    | 0.00050359 | 0.00050359 | 0.00050359 |   0.0 |  0.00
Kspace  | 1.3572     | 1.3572     | 1.3572     |   0.0 |  0.13
Neigh   | 0.0095147  | 0.0095147  | 0.0095147  |   0.0 |  0.00
Comm    | 0.067901   | 0.067901   | 0.067901   |   0.0 |  0.01
Output  | 4.771e-05  | 4.771e-05  | 4.771e-05  |   0.0 |  0.00
Modify  | 0.068987   | 0.068987   | 0.068987   |   0.0 |  0.01
Other   |            | 0.009378   |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5024 ave        5024 max        5024 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          73395 ave       73395 max       73395 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 73395
Ave neighs/atom = 271.83333
Ave special neighs/atom = 0
Neighbor list builds = 1
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28214796
  estimated absolute RMS force accuracy = 0.036245543
  estimated relative force accuracy = 0.00010915238
  KSpace vectors: actual max1d max3d = 197 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28214796
  estimated absolute RMS force accuracy = 0.036245543
  estimated relative force accuracy = 0.00010915238
  KSpace vectors: actual max1d max3d = 197 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.29 | 18.29 | 18.29 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   304.62658      6703.0195     -51526.037      244.26113     -51281.775      3595.3935      3.9826232      16.763281      15.536228      13.805172    
     17000   308.96737      1705.5119     -51544.455      247.74175     -51296.714      3606.4995      3.970359       16.817438      15.645779      13.706572    
     18000   274.27815     -2652.8374     -51537.674      219.92662     -51317.748      3620.8336      3.9546411      16.701675      15.592871      13.903447    
     19000   268.20094     -3338.9795     -51515.948      215.05368     -51300.894      3628.3722      3.9464246      16.818265      15.642832      13.79162     
     20000   323.92978     -2048.9561     -51538.94       259.73918     -51279.201      3616.3992      3.9594903      16.798217      15.561614      13.834343    
Loop time of 977.293 on 1 procs for 4000 steps with 270 atoms

Performance: 0.177 ns/day, 135.735 hours/ns, 4.093 timesteps/s, 1.105 katom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 3.7921     | 3.7921     | 3.7921     |   0.0 |  0.39
Bond    | 0.00057184 | 0.00057184 | 0.00057184 |   0.0 |  0.00
Kspace  | 973.33     | 973.33     | 973.33     |   0.0 | 99.59
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.080179   | 0.080179   | 0.080179   |   0.0 |  0.01
Output  | 4.6957e-05 | 4.6957e-05 | 4.6957e-05 |   0.0 |  0.00
Modify  | 0.078512   | 0.078512   | 0.078512   |   0.0 |  0.01
Other   |            | 0.01137    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5054 ave        5054 max        5054 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          73303 ave       73303 max       73303 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 73303
Ave neighs/atom = 271.49259
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28209634
  estimated absolute RMS force accuracy = 0.036377921
  estimated relative force accuracy = 0.00010955103
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 4 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28209634
  estimated absolute RMS force accuracy = 0.036377921
  estimated relative force accuracy = 0.00010955103
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 4 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.29 | 18.29 | 18.29 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   323.92978     -2048.3635     -51538.934      259.73918     -51279.195      3616.3992      3.9594903      16.798217      15.561614      13.834343    
     21000   341.40114      6584.1751     -51534.16       273.74838     -51260.411      3598.451       3.9792393      16.718554      15.586171      13.809483    
     22000   296.08754      4227.4917     -51553.41       237.41421     -51315.996      3598.5952      3.9790798      16.786673      15.594145      13.746964    
     23000   289.41518     -4083.7268     -51544.452      232.06406     -51312.388      3621.5088      3.9539038      16.803089      15.563855      13.847878    
     24000   337.94677     -6605.94       -51521.302      270.97853     -51250.323      3635.4645      3.9387257      16.772805      15.682053      13.821376    
Loop time of 1055.38 on 1 procs for 4000 steps with 270 atoms

Performance: 0.164 ns/day, 146.581 hours/ns, 3.790 timesteps/s, 1.023 katom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1053.8     | 1053.8     | 1053.8     |   0.0 | 99.85
Bond    | 0.00075307 | 0.00075307 | 0.00075307 |   0.0 |  0.00
Kspace  | 1.4187     | 1.4187     | 1.4187     |   0.0 |  0.13
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.077202   | 0.077202   | 0.077202   |   0.0 |  0.01
Output  | 4.3417e-05 | 4.3417e-05 | 4.3417e-05 |   0.0 |  0.00
Modify  | 0.088412   | 0.088412   | 0.088412   |   0.0 |  0.01
Other   |            | 0.01064    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5003 ave        5003 max        5003 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          72795 ave       72795 max       72795 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 72795
Ave neighs/atom = 269.61111
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28204974
  estimated absolute RMS force accuracy = 0.037136006
  estimated relative force accuracy = 0.00011183398
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28204974
  estimated absolute RMS force accuracy = 0.037136006
  estimated relative force accuracy = 0.00011183398
  KSpace vectors: actual max1d max3d = 199 7 1687
                  kxmax kymax kzmax  = 5 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 1:58:03
