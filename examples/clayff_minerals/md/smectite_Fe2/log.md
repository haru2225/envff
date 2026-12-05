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
  orthogonal box = (0 0 0) to (15.48 17.932 18.694)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  480 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  2 = max angles/atom
  orthogonal box = (0 0 0) to (15.48 17.932 18.694)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  48 bonds
  reading angles ...
  96 angles
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     1 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.003 seconds
pair_coeff 1 1 1.3298e-06 4.271235724  # ao
pair_coeff 2 2 9.0298e-06 4.906179241  # feo
pair_coeff 3 3 0 0  # ho
pair_coeff 4 4 0.1554 3.165541325  # ob
pair_coeff 5 5 0.1554 3.165541325  # oh
pair_coeff 6 6 1.8405e-06 3.302027009  # st
bond_coeff 1 554.1349 1  # oh-ho
angle_coeff 1 30 109.47  # X-oh-ho
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
  triclinic box = (0 0 0) to (15.48 17.932 18.694) with tilt (0 0 0)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28537563
  estimated absolute RMS force accuracy = 0.035006575
  estimated relative force accuracy = 0.00010542126
  KSpace vectors: actual max1d max3d = 359 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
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
Per MPI rank memory allocation (min/avg/max) = 17.24 | 17.24 | 17.24 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              216718.76     -109543.31      0             -109543.31      5189.2181      2.9888615      15.48          17.932         18.694       
       300   0             -1108.0587     -113897.77      0             -113897.77      5603.6069      2.7678341      15.643218      18.18531       19.697942    
Loop time of 2.45078 on 1 procs for 300 steps with 480 atoms

64.3% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -109543.306393244  -113897.670578026  -113897.764884562
  Force two-norm initial, final = 28694.904 248.98183
  Force max component initial, final = 17003.191 111.15474
  Final line search alpha, max atom move = 4.9452251e-06 0.00054968523
  Iterations, force evaluations = 300 301

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1.6873     | 1.6873     | 1.6873     |   0.0 | 68.85
Bond    | 0.0082379  | 0.0082379  | 0.0082379  |   0.0 |  0.34
Kspace  | 0.67546    | 0.67546    | 0.67546    |   0.0 | 27.56
Neigh   | 0.02618    | 0.02618    | 0.02618    |   0.0 |  1.07
Comm    | 0.012121   | 0.012121   | 0.012121   |   0.0 |  0.49
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.0415     |            |       |  1.69

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5571 ave        5571 max        5571 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         150156 ave      150156 max      150156 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 150156
Ave neighs/atom = 312.825
Ave special neighs/atom = 0.2
Neighbor list builds = 1
Dangerous builds = 0
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2847018
  estimated absolute RMS force accuracy = 0.033745917
  estimated relative force accuracy = 0.00010162483
  KSpace vectors: actual max1d max3d = 375 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.67 | 17.67 | 17.67 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            2380.1803     -113897.86      428.3424      -113469.52      5603.6069      2.7678341      15.643218      18.18531       19.697942    
      1000   294.84793      7643.8002     -113679.12      420.98624     -113258.13      5603.6069      2.7678341      15.643218      18.18531       19.697942    
      2000   299.32226      18736.594     -113704.77      427.37472     -113277.39      5603.6069      2.7678341      15.643218      18.18531       19.697942    
      3000   296.3968       3223.7573     -113730.11      423.19772     -113306.91      5603.6069      2.7678341      15.643218      18.18531       19.697942    
      4000   307.61782      13859.437     -113766.21      439.2192      -113326.99      5603.6069      2.7678341      15.643218      18.18531       19.697942    
Loop time of 22.5025 on 1 procs for 4000 steps with 480 atoms

Performance: 7.679 ns/day, 3.125 hours/ns, 177.758 timesteps/s, 85.324 katom-step/s
69.2% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 14.03      | 14.03      | 14.03      |   0.0 | 62.35
Bond    | 0.046955   | 0.046955   | 0.046955   |   0.0 |  0.21
Kspace  | 8.0058     | 8.0058     | 8.0058     |   0.0 | 35.58
Neigh   | 0.090377   | 0.090377   | 0.090377   |   0.0 |  0.40
Comm    | 0.19735    | 0.19735    | 0.19735    |   0.0 |  0.88
Output  | 0.00036392 | 0.00036392 | 0.00036392 |   0.0 |  0.00
Modify  | 0.11316    | 0.11316    | 0.11316    |   0.0 |  0.50
Other   |            | 0.01801    |            |       |  0.08

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5628 ave        5628 max        5628 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         148868 ave      148868 max      148868 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 148868
Ave neighs/atom = 310.14167
Ave special neighs/atom = 0.2
Neighbor list builds = 8
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2847018
  estimated absolute RMS force accuracy = 0.033745917
  estimated relative force accuracy = 0.00010162483
  KSpace vectors: actual max1d max3d = 375 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.68 | 17.68 | 17.68 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   307.61782      13859.437     -113766.21      439.2192      -113326.99      5603.6069      2.7678341      15.643218      18.18531       19.697942    
      5000   291.57427      8409.163      -113750.56      416.31208     -113334.25      5457.3573      2.8420082      15.77503       18.3239        18.879665    
      6000   296.3697       7219.9415     -113782.57      423.15903     -113359.41      5512.6119      2.8135219      15.77111       18.272125      19.129609    
      7000   298.47812      6180.467      -113843.77      426.16946     -113417.6       5425.5029      2.8586943      15.776048      18.259626      18.834318    
      8000   307.55894      2964.6107     -113835.09      439.13512     -113395.95      5515.3723      2.8121137      15.792258      18.27872       19.106663    
Loop time of 668.386 on 1 procs for 4000 steps with 480 atoms

Performance: 0.259 ns/day, 92.831 hours/ns, 5.985 timesteps/s, 2.873 katom-step/s
2.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 661.59     | 661.59     | 661.59     |   0.0 | 98.98
Bond    | 0.040854   | 0.040854   | 0.040854   |   0.0 |  0.01
Kspace  | 6.116      | 6.116      | 6.116      |   0.0 |  0.92
Neigh   | 0.32037    | 0.32037    | 0.32037    |   0.0 |  0.05
Comm    | 0.14571    | 0.14571    | 0.14571    |   0.0 |  0.02
Output  | 5.6167e-05 | 5.6167e-05 | 5.6167e-05 |   0.0 |  0.00
Modify  | 0.15208    | 0.15208    | 0.15208    |   0.0 |  0.02
Other   |            | 0.01787    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5752 ave        5752 max        5752 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         152881 ave      152881 max      152881 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 152881
Ave neighs/atom = 318.50208
Ave special neighs/atom = 0.2
Neighbor list builds = 30
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28484113
  estimated absolute RMS force accuracy = 0.036497099
  estimated relative force accuracy = 0.00010990993
  KSpace vectors: actual max1d max3d = 359 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28484113
  estimated absolute RMS force accuracy = 0.036497099
  estimated relative force accuracy = 0.00010990993
  KSpace vectors: actual max1d max3d = 359 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   307.55894      2964.6921     -113835.09      439.13512     -113395.95      5515.3723      2.8121137      15.792258      18.27872       19.106663    
      9000   298.93217      330.69563     -113826.12      426.81775     -113399.3       5404.7604      2.8696654      15.808747      18.273932      18.708846    
     10000   295.85989      3578.1385     -113841.89      422.43113     -113419.45      5409.7529      2.8670171      15.784637      18.300978      18.727013    
     11000   335.92916      2761.8813     -113880.28      479.64235     -113400.63      5451.9053      2.8448502      15.793288      18.298327      18.865328    
     12000   300.48234      5278.9657     -113868         429.0311      -113438.97      5409.0377      2.8673962      15.757467      18.234877      18.824816    
Loop time of 20.6663 on 1 procs for 4000 steps with 480 atoms

Performance: 8.361 ns/day, 2.870 hours/ns, 193.552 timesteps/s, 92.905 katom-step/s
78.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 13.061     | 13.061     | 13.061     |   0.0 | 63.20
Bond    | 0.050128   | 0.050128   | 0.050128   |   0.0 |  0.24
Kspace  | 6.8488     | 6.8488     | 6.8488     |   0.0 | 33.14
Neigh   | 0.34261    | 0.34261    | 0.34261    |   0.0 |  1.66
Comm    | 0.17503    | 0.17503    | 0.17503    |   0.0 |  0.85
Output  | 5.725e-05  | 5.725e-05  | 5.725e-05  |   0.0 |  0.00
Modify  | 0.1704     | 0.1704     | 0.1704     |   0.0 |  0.82
Other   |            | 0.01852    |            |       |  0.09

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5891 ave        5891 max        5891 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         153519 ave      153519 max      153519 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 153519
Ave neighs/atom = 319.83125
Ave special neighs/atom = 0.2
Neighbor list builds = 30
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28501195
  estimated absolute RMS force accuracy = 0.03552505
  estimated relative force accuracy = 0.00010698263
  KSpace vectors: actual max1d max3d = 356 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28501195
  estimated absolute RMS force accuracy = 0.03552505
  estimated relative force accuracy = 0.00010698263
  KSpace vectors: actual max1d max3d = 356 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   300.48234      5279.6768     -113867.99      429.0311      -113438.96      5409.0377      2.8673962      15.757467      18.234877      18.824816    
     13000   286.27131      3625.3626     -113861.14      408.74047     -113452.4       5414.8828      2.864301       15.810754      18.285451      18.729699    
     14000   281.70125      11008.22      -113828.33      402.21531     -113426.11      5401.5299      2.8713817      15.754613      18.23011       18.80701     
     15000   300.5003       5579.6917     -113821.75      429.05674     -113392.69      5445.5245      2.8481837      15.750496      18.285343      18.90786     
     16000   311.16517     -3430.1898     -113835.39      444.28413     -113391.1       5423.6124      2.8596907      15.850548      18.265651      18.733081    
Loop time of 2102.65 on 1 procs for 4000 steps with 480 atoms

Performance: 0.082 ns/day, 292.035 hours/ns, 1.902 timesteps/s, 913.131 atom-step/s
0.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1058.3     | 1058.3     | 1058.3     |   0.0 | 50.33
Bond    | 0.036199   | 0.036199   | 0.036199   |   0.0 |  0.00
Kspace  | 1043.8     | 1043.8     | 1043.8     |   0.0 | 49.64
Neigh   | 0.26158    | 0.26158    | 0.26158    |   0.0 |  0.01
Comm    | 0.14256    | 0.14256    | 0.14256    |   0.0 |  0.01
Output  | 8.0125e-05 | 8.0125e-05 | 8.0125e-05 |   0.0 |  0.00
Modify  | 0.139      | 0.139      | 0.139      |   0.0 |  0.01
Other   |            | 0.03451    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5875 ave        5875 max        5875 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         154257 ave      154257 max      154257 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 154257
Ave neighs/atom = 321.36875
Ave special neighs/atom = 0.2
Neighbor list builds = 20
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28498834
  estimated absolute RMS force accuracy = 0.035308808
  estimated relative force accuracy = 0.00010633143
  KSpace vectors: actual max1d max3d = 352 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28498834
  estimated absolute RMS force accuracy = 0.035308808
  estimated relative force accuracy = 0.00010633143
  KSpace vectors: actual max1d max3d = 352 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   311.16517     -3430.2881     -113835.39      444.28413     -113391.1       5423.6124      2.8596907      15.850548      18.265651      18.733081    
     17000   290.39839      1488.1843     -113839.93      414.63315     -113425.29      5397.263       2.8736517      15.73039       18.286426      18.763128    
     18000   294.06943     -3871.1421     -113872.06      419.87469     -113452.19      5473.1756      2.8337943      15.836104      18.254658      18.932909    
     19000   288.09357     -2839.8282     -113896.43      411.34231     -113485.08      5459.7654      2.8407547      15.78732       18.34066       18.856045    
     20000   291.10023      10487.826     -113913.81      415.63524     -113498.18      5361.447       2.8928486      15.782703      18.207556      18.657308    
Loop time of 2962.94 on 1 procs for 4000 steps with 480 atoms

Performance: 0.058 ns/day, 411.520 hours/ns, 1.350 timesteps/s, 648.004 atom-step/s
0.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1942.9     | 1942.9     | 1942.9     |   0.0 | 65.57
Bond    | 0.028037   | 0.028037   | 0.028037   |   0.0 |  0.00
Kspace  | 1019.6     | 1019.6     | 1019.6     |   0.0 | 34.41
Neigh   | 0.23727    | 0.23727    | 0.23727    |   0.0 |  0.01
Comm    | 0.11966    | 0.11966    | 0.11966    |   0.0 |  0.00
Output  | 4.2459e-05 | 4.2459e-05 | 4.2459e-05 |   0.0 |  0.00
Modify  | 0.1077     | 0.1077     | 0.1077     |   0.0 |  0.00
Other   |            | 0.013      |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5886 ave        5886 max        5886 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         153756 ave      153756 max      153756 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 153756
Ave neighs/atom = 320.325
Ave special neighs/atom = 0.2
Neighbor list builds = 24
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28508945
  estimated absolute RMS force accuracy = 0.035090716
  estimated relative force accuracy = 0.00010567465
  KSpace vectors: actual max1d max3d = 352 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28508945
  estimated absolute RMS force accuracy = 0.035090716
  estimated relative force accuracy = 0.00010567465
  KSpace vectors: actual max1d max3d = 352 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   291.10023      10488.444     -113913.8       415.63524     -113498.17      5361.447       2.8928486      15.782703      18.207556      18.657308    
     21000   274.41416     -2042.412      -113898.1       391.81074     -113506.29      5449.6223      2.846042       15.789088      18.300347      18.860363    
     22000   304.88098      320.17513     -113917.13      435.31151     -113481.82      5440.7163      2.8507007      15.803472      18.21741       18.898047    
     23000   302.27694      6531.1958     -113907.45      431.59343     -113475.85      5394.2445      2.8752597      15.771003      18.296452      18.694095    
     24000   310.96822      3397.2402     -113906.21      444.00292     -113462.2       5402.8181      2.8706971      15.795188      18.261639      18.730777    
Loop time of 2091.35 on 1 procs for 4000 steps with 480 atoms

Performance: 0.083 ns/day, 290.465 hours/ns, 1.913 timesteps/s, 918.068 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1016.2     | 1016.2     | 1016.2     |   0.0 | 48.59
Bond    | 0.02259    | 0.02259    | 0.02259    |   0.0 |  0.00
Kspace  | 1074.8     | 1074.8     | 1074.8     |   0.0 | 51.39
Neigh   | 0.20403    | 0.20403    | 0.20403    |   0.0 |  0.01
Comm    | 0.080983   | 0.080983   | 0.080983   |   0.0 |  0.00
Output  | 4.6125e-05 | 4.6125e-05 | 4.6125e-05 |   0.0 |  0.00
Modify  | 0.087496   | 0.087496   | 0.087496   |   0.0 |  0.00
Other   |            | 0.01015    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5869 ave        5869 max        5869 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         153560 ave      153560 max      153560 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 153560
Ave neighs/atom = 319.91667
Ave special neighs/atom = 0.2
Neighbor list builds = 23
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28502204
  estimated absolute RMS force accuracy = 0.035307116
  estimated relative force accuracy = 0.00010632633
  KSpace vectors: actual max1d max3d = 356 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28502204
  estimated absolute RMS force accuracy = 0.035307116
  estimated relative force accuracy = 0.00010632633
  KSpace vectors: actual max1d max3d = 356 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 15 of 15 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 2:11:11
