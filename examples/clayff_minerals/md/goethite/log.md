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
  triclinic box = (0 0 0) to (12.122503 13.812356 19.933098) with tilt (2.06e-06 -4.54e-06 -6.612e-05)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  384 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  3 = max angles/atom
  triclinic box = (0 0 0) to (12.122503 13.812356 19.933098) with tilt (2.06e-06 -4.54e-06 -6.612e-05)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  96 bonds
  reading angles ...
  288 angles
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     1 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.004 seconds
pair_coeff 1 1 9.0298e-06 4.906179241  # feo
pair_coeff 2 2 0 0  # ho
pair_coeff 3 3 0.1554 3.165541325  # ob
pair_coeff 4 4 0.1554 3.165541325  # oh
bond_coeff 1 554.1349 1  # oh-ho
angle_coeff 1 30 109.47  # X-oh-ho
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
  triclinic box = (0 0 0) to (12.122503 13.812356 19.933098) with tilt (2.06e-06 -4.54e-06 -6.612e-05)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27973333
  estimated absolute RMS force accuracy = 0.035035747
  estimated relative force accuracy = 0.00010550911
  KSpace vectors: actual max1d max3d = 235 5 665
                  kxmax kymax kzmax  = 4 4 5
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 3 3 4
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 17.53 | 17.53 | 17.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              672711.67     -40204.786      0             -40204.786      3337.6043      4.2437656      12.122503      13.812356      19.933098    
       119   0              1821.2393     -43585.418      0             -43585.418      4254.0797      3.3295121      13.547086      14.548174      21.584961    
Loop time of 0.96788 on 1 procs for 119 steps with 384 atoms

56.5% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -40204.7863333415  -43585.3892128374  -43585.4047602254
  Force two-norm initial, final = 56938.726 637.07253
  Force max component initial, final = 35352.742 389.71629
  Final line search alpha, max atom move = 3.9960497e-08 1.5573257e-05
  Iterations, force evaluations = 119 126

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.73635    | 0.73635    | 0.73635    |   0.0 | 76.08
Bond    | 0.0047592  | 0.0047592  | 0.0047592  |   0.0 |  0.49
Kspace  | 0.15988    | 0.15988    | 0.15988    |   0.0 | 16.52
Neigh   | 0.03395    | 0.03395    | 0.03395    |   0.0 |  3.51
Comm    | 0.0078465  | 0.0078465  | 0.0078465  |   0.0 |  0.81
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.0251     |            |       |  2.59

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5600 ave        5600 max        5600 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         127488 ave      127488 max      127488 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 127488
Ave neighs/atom = 332
Ave special neighs/atom = 0.5
Neighbor list builds = 2
Dangerous builds = 0
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2775565
  estimated absolute RMS force accuracy = 0.033368988
  estimated relative force accuracy = 0.00010048972
  KSpace vectors: actual max1d max3d = 223 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.96 | 17.96 | 17.96 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            5489.1911     -43585.583      342.49507     -43243.088      4254.0797      3.3295121      13.547086      14.548174      21.584961    
      1000   323.63344      10744.889     -43537.251      369.47619     -43167.775      4254.0797      3.3295121      13.547086      14.548174      21.584961    
      2000   311.56773      12370.402     -43542.495      355.70138     -43186.794      4254.0797      3.3295121      13.547086      14.548174      21.584961    
      3000   259.95246      4188.9382     -43495.922      296.77479     -43199.148      4254.0797      3.3295121      13.547086      14.548174      21.584961    
      4000   339.23187      7079.7297     -43559.375      387.28415     -43172.091      4254.0797      3.3295121      13.547086      14.548174      21.584961    
Loop time of 15.9239 on 1 procs for 4000 steps with 384 atoms

Performance: 10.852 ns/day, 2.212 hours/ns, 251.195 timesteps/s, 96.459 katom-step/s
68.6% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 11.771     | 11.771     | 11.771     |   0.0 | 73.92
Bond    | 0.12981    | 0.12981    | 0.12981    |   0.0 |  0.82
Kspace  | 3.7906     | 3.7906     | 3.7906     |   0.0 | 23.80
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.17339    | 0.17339    | 0.17339    |   0.0 |  1.09
Output  | 5.9918e-05 | 5.9918e-05 | 5.9918e-05 |   0.0 |  0.00
Modify  | 0.043012   | 0.043012   | 0.043012   |   0.0 |  0.27
Other   |            | 0.01562    |            |       |  0.10

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5600 ave        5600 max        5600 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         124992 ave      124992 max      124992 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 124992
Ave neighs/atom = 325.5
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2775565
  estimated absolute RMS force accuracy = 0.033368988
  estimated relative force accuracy = 0.00010048972
  KSpace vectors: actual max1d max3d = 223 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.97 | 17.97 | 17.97 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   339.23187      7079.7297     -43559.375      387.28415     -43172.091      4254.0797      3.3295121      13.547086      14.548174      21.584961    
      5000   286.89637      1621.9236     -43522.011      327.53531     -43194.475      4295.3473      3.2975238      13.592427      14.72659       21.458486    
      6000   285.18853      5284.5326     -43512.939      325.58555     -43187.353      4266.4929      3.3198251      13.55595       14.902944      21.118787    
      7000   332.37967     -970.58544     -43534.793      379.46133     -43155.332      4292.9952      3.2993305      13.672673      14.71188       21.34218     
      8000   282.1501      -1366.9574     -43510.812      322.11674     -43188.696      4305.7686      3.2895428      13.596031      14.756285      21.461571    
Loop time of 665.185 on 1 procs for 4000 steps with 384 atoms

Performance: 0.260 ns/day, 92.387 hours/ns, 6.013 timesteps/s, 2.309 katom-step/s
1.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 660.88     | 660.88     | 660.88     |   0.0 | 99.35
Bond    | 0.13057    | 0.13057    | 0.13057    |   0.0 |  0.02
Kspace  | 3.8174     | 3.8174     | 3.8174     |   0.0 |  0.57
Neigh   | 0.017774   | 0.017774   | 0.017774   |   0.0 |  0.00
Comm    | 0.18229    | 0.18229    | 0.18229    |   0.0 |  0.03
Output  | 5.9458e-05 | 5.9458e-05 | 5.9458e-05 |   0.0 |  0.00
Modify  | 0.14525    | 0.14525    | 0.14525    |   0.0 |  0.02
Other   |            | 0.01663    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5588 ave        5588 max        5588 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         121601 ave      121601 max      121601 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 121601
Ave neighs/atom = 316.66927
Ave special neighs/atom = 0.5
Neighbor list builds = 1
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27744769
  estimated absolute RMS force accuracy = 0.033448105
  estimated relative force accuracy = 0.00010072798
  KSpace vectors: actual max1d max3d = 225 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27744769
  estimated absolute RMS force accuracy = 0.033448105
  estimated relative force accuracy = 0.00010072798
  KSpace vectors: actual max1d max3d = 225 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.97 | 17.97 | 17.97 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   282.1501      -1366.7122     -43510.811      322.11674     -43188.694      4305.7686      3.2895428      13.596031      14.756285      21.461571    
      9000   285.47453      2209.8587     -43520.147      325.91207     -43194.234      4272.0096      3.315538       13.551607      14.874845      21.192831    
     10000   317.69805      1789.1986     -43491.475      362.70006     -43128.775      4293.864       3.298663       13.668211      14.729296      21.32822     
     11000   305.58524      1805.7282     -43519.145      348.87147     -43170.273      4300.4163      3.293637       13.584306      14.747888      21.465608    
     12000   273.68226      196.20403     -43510.131      312.44942     -43197.682      4280.8566      3.308686       13.561011      14.846889      21.261953    
Loop time of 12.32 on 1 procs for 4000 steps with 384 atoms

Performance: 14.026 ns/day, 1.711 hours/ns, 324.675 timesteps/s, 124.675 katom-step/s
80.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 8.876      | 8.876      | 8.876      |   0.0 | 72.05
Bond    | 0.10119    | 0.10119    | 0.10119    |   0.0 |  0.82
Kspace  | 3.0711     | 3.0711     | 3.0711     |   0.0 | 24.93
Neigh   | 0.0035903  | 0.0035903  | 0.0035903  |   0.0 |  0.03
Comm    | 0.13009    | 0.13009    | 0.13009    |   0.0 |  1.06
Output  | 4.8375e-05 | 4.8375e-05 | 4.8375e-05 |   0.0 |  0.00
Modify  | 0.12491    | 0.12491    | 0.12491    |   0.0 |  1.01
Other   |            | 0.01304    |            |       |  0.11

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5556 ave        5556 max        5556 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         123636 ave      123636 max      123636 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 123636
Ave neighs/atom = 321.96875
Ave special neighs/atom = 0.5
Neighbor list builds = 1
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27749997
  estimated absolute RMS force accuracy = 0.0334946
  estimated relative force accuracy = 0.00010086799
  KSpace vectors: actual max1d max3d = 229 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27749997
  estimated absolute RMS force accuracy = 0.0334946
  estimated relative force accuracy = 0.00010086799
  KSpace vectors: actual max1d max3d = 229 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.97 | 17.97 | 17.97 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   273.68226      195.63552     -43510.137      312.44942     -43197.688      4280.8566      3.308686       13.561011      14.846889      21.261953    
     13000   308.78209      1695.4922     -43535.423      352.52115     -43182.902      4288.7626      3.3025867      13.689831      14.726357      21.273482    
     14000   319.26199     -2063.6396     -43532.852      364.48553     -43168.367      4304.8674      3.2902314      13.562052      14.780186      21.476053    
     15000   308.14903     -2364.8485     -43519.132      351.79842     -43167.333      4290.7084      3.3010889      13.578432      14.853789      21.273656    
     16000   301.88541     -2418.1485     -43531.884      344.64755     -43187.236      4288.7748      3.3025773      13.671381      14.745946      21.273955    
Loop time of 13.8663 on 1 procs for 4000 steps with 384 atoms

Performance: 12.462 ns/day, 1.926 hours/ns, 288.470 timesteps/s, 110.772 katom-step/s
80.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 10.017     | 10.017     | 10.017     |   0.0 | 72.24
Bond    | 0.12889    | 0.12889    | 0.12889    |   0.0 |  0.93
Kspace  | 3.4125     | 3.4125     | 3.4125     |   0.0 | 24.61
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.16788    | 0.16788    | 0.16788    |   0.0 |  1.21
Output  | 9.6209e-05 | 9.6209e-05 | 9.6209e-05 |   0.0 |  0.00
Modify  | 0.12583    | 0.12583    | 0.12583    |   0.0 |  0.91
Other   |            | 0.01385    |            |       |  0.10

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5588 ave        5588 max        5588 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         123468 ave      123468 max      123468 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 123468
Ave neighs/atom = 321.53125
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27748332
  estimated absolute RMS force accuracy = 0.033440594
  estimated relative force accuracy = 0.00010070536
  KSpace vectors: actual max1d max3d = 224 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27748332
  estimated absolute RMS force accuracy = 0.033440594
  estimated relative force accuracy = 0.00010070536
  KSpace vectors: actual max1d max3d = 224 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.97 | 17.97 | 17.97 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   301.88541     -2418.0033     -43531.882      344.64755     -43187.235      4288.7748      3.3025773      13.671381      14.745946      21.273955    
     17000   311.56937     -81.466407     -43546.974      355.70325     -43191.27       4296.9992      3.2962562      13.562003      14.778676      21.439069    
     18000   294.53769     -2010.8311     -43520.531      336.25902     -43184.272      4290.5134      3.301239       13.557531      14.857358      21.300367    
     19000   324.97038     -399.24066     -43529.971      371.00251     -43158.968      4291.6648      3.3003533      13.703321      14.75456       21.226269    
     20000   303.34523      2689.2443     -43516.821      346.31416     -43170.507      4284.7893      3.3056492      13.526393      14.788913      21.419593    
Loop time of 14.1549 on 1 procs for 4000 steps with 384 atoms

Performance: 12.208 ns/day, 1.966 hours/ns, 282.588 timesteps/s, 108.514 katom-step/s
78.6% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 10.188     | 10.188     | 10.188     |   0.0 | 71.97
Bond    | 0.12194    | 0.12194    | 0.12194    |   0.0 |  0.86
Kspace  | 3.5363     | 3.5363     | 3.5363     |   0.0 | 24.98
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.16083    | 0.16083    | 0.16083    |   0.0 |  1.14
Output  | 7.25e-05   | 7.25e-05   | 7.25e-05   |   0.0 |  0.00
Modify  | 0.12993    | 0.12993    | 0.12993    |   0.0 |  0.92
Other   |            | 0.01814    |            |       |  0.13

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5600 ave        5600 max        5600 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         123170 ave      123170 max      123170 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 123170
Ave neighs/atom = 320.75521
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2774917
  estimated absolute RMS force accuracy = 0.033463895
  estimated relative force accuracy = 0.00010077553
  KSpace vectors: actual max1d max3d = 229 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2774917
  estimated absolute RMS force accuracy = 0.033463895
  estimated relative force accuracy = 0.00010077553
  KSpace vectors: actual max1d max3d = 229 6 1098
                  kxmax kymax kzmax  = 4 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.97 | 17.97 | 17.97 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   303.34523      2689.1875     -43516.822      346.31416     -43170.507      4284.7893      3.3056492      13.526393      14.788913      21.419593    
     21000   307.36668     -525.7494      -43542.089      350.90524     -43191.184      4281.6224      3.3080942      13.561313      14.815953      21.309685    
     22000   295.94684     -1693.9421     -43523.959      337.86778     -43186.092      4298.8301      3.2948523      13.708274      14.749203      21.261748    
     23000   303.73023     -339.94552     -43506.019      346.75369     -43159.265      4304.1273      3.2907972      13.540986      14.80787       21.465561    
     24000   300.37032     -452.83832     -43530.711      342.91785     -43187.794      4286.2816      3.3044983      13.575492      14.789896      21.348139    
Loop time of 2096.76 on 1 procs for 4000 steps with 384 atoms

Performance: 0.082 ns/day, 291.217 hours/ns, 1.908 timesteps/s, 732.559 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1046.6     | 1046.6     | 1046.6     |   0.0 | 49.91
Bond    | 0.095852   | 0.095852   | 0.095852   |   0.0 |  0.00
Kspace  | 2.8934     | 2.8934     | 2.8934     |   0.0 |  0.14
Neigh   | 1046.9     | 1046.9     | 1046.9     |   0.0 | 49.93
Comm    | 0.11619    | 0.11619    | 0.11619    |   0.0 |  0.01
Output  | 5.2625e-05 | 5.2625e-05 | 5.2625e-05 |   0.0 |  0.00
Modify  | 0.11215    | 0.11215    | 0.11215    |   0.0 |  0.01
Other   |            | 0.01453    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5606 ave        5606 max        5606 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         123154 ave      123154 max      123154 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 123154
Ave neighs/atom = 320.71354
Ave special neighs/atom = 0.5
Neighbor list builds = 4
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27748856
  estimated absolute RMS force accuracy = 0.033463245
  estimated relative force accuracy = 0.00010077357
  KSpace vectors: actual max1d max3d = 225 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27748856
  estimated absolute RMS force accuracy = 0.033463245
  estimated relative force accuracy = 0.00010077357
  KSpace vectors: actual max1d max3d = 225 6 1098
                  kxmax kymax kzmax  = 3 4 6
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 0:46:59
