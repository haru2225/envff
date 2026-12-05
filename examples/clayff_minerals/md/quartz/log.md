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
  triclinic box = (0 0 0) to (14.744898 12.769458 10.862602) with tilt (-7.3724476 0 0)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  162 atoms
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     0 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.001 seconds
pair_coeff 1 1 0.1554 3.165541325  # ob
pair_coeff 2 2 1.8405e-06 3.302027009  # st
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  triclinic box = (0 0 0) to (14.744898 12.769458 10.862602) with tilt (-7.3724476 0 0)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28766441
  estimated absolute RMS force accuracy = 0.035978492
  estimated relative force accuracy = 0.00010834816
  KSpace vectors: actual max1d max3d = 124 5 665
                  kxmax kymax kzmax  = 3 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 4 3 2
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 16.12 | 16.12 | 16.12 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0             -149364.39     -51194.312      0             -51194.312      2045.2581      2.6342422      14.744898      12.769458      10.862602    
       139   0             -4043.1151     -51471.864      0             -51471.864      1982.618       2.7174702      14.635468      12.678589      10.68468     
Loop time of 0.19032 on 1 procs for 139 steps with 162 atoms

94.7% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -51194.3120802069  -51471.8505224513   -51471.864517861
  Force two-norm initial, final = 7731.7047 235.13382
  Force max component initial, final = 4483.593 138.16799
  Final line search alpha, max atom move = 2.1923877e-07 3.0291779e-05
  Iterations, force evaluations = 139 183

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.15199    | 0.15199    | 0.15199    |   0.0 | 79.86
Bond    | 1.7996e-05 | 1.7996e-05 | 1.7996e-05 |   0.0 |  0.01
Kspace  | 0.025918   | 0.025918   | 0.025918   |   0.0 | 13.62
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0026071  | 0.0026071  | 0.0026071  |   0.0 |  1.37
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.009783   |            |       |  5.14

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4113 ave        4113 max        4113 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          46980 ave       46980 max       46980 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 46980
Ave neighs/atom = 290
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28793461
  estimated absolute RMS force accuracy = 0.035117155
  estimated relative force accuracy = 0.00010575427
  KSpace vectors: actual max1d max3d = 124 6 1098
                  kxmax kymax kzmax  = 3 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.55 | 16.55 | 16.55 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300           -728.59251     -51471.888      143.97313     -51327.914      1982.618       2.7174702      14.635468      12.678589      10.68468     
      1000   334.51151      52753.079     -51347.261      160.53556     -51186.726      1982.618       2.7174702      14.635468      12.678589      10.68468     
      2000   299.00251      57827.311     -51352.672      143.49442     -51209.177      1982.618       2.7174702      14.635468      12.678589      10.68468     
      3000   285.44305      58127.938     -51355.001      136.98709     -51218.014      1982.618       2.7174702      14.635468      12.678589      10.68468     
      4000   309.48949      53349.591     -51354.712      148.52723     -51206.185      1982.618       2.7174702      14.635468      12.678589      10.68468     
Loop time of 951.526 on 1 procs for 4000 steps with 162 atoms

Performance: 0.182 ns/day, 132.156 hours/ns, 4.204 timesteps/s, 681.011 atom-step/s
0.2% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1.9778     | 1.9778     | 1.9778     |   0.0 |  0.21
Bond    | 0.00054143 | 0.00054143 | 0.00054143 |   0.0 |  0.00
Kspace  | 0.55472    | 0.55472    | 0.55472    |   0.0 |  0.06
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 948.97     | 948.97     | 948.97     |   0.0 | 99.73
Output  | 4.0542e-05 | 4.0542e-05 | 4.0542e-05 |   0.0 |  0.00
Modify  | 0.010952   | 0.010952   | 0.010952   |   0.0 |  0.00
Other   |            | 0.01054    |            |       |  0.00

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4275 ave        4275 max        4275 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          48150 ave       48150 max       48150 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 48150
Ave neighs/atom = 297.22222
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28793461
  estimated absolute RMS force accuracy = 0.035117155
  estimated relative force accuracy = 0.00010575427
  KSpace vectors: actual max1d max3d = 124 6 1098
                  kxmax kymax kzmax  = 3 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.57 | 16.57 | 16.57 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   309.48949      53349.591     -51354.712      148.52723     -51206.185      1982.618       2.7174702      14.635468      12.678589      10.68468     
      5000   287.23488     -19075.112     -51428.945      137.84701     -51291.098      2153.5353      2.5017957      15.004505      12.984191      11.053897    
      6000   276.91079      9891.8859     -51419.549      132.89237     -51286.656      2094.5656      2.5722304      14.879653      12.876003      10.932515    
      7000   340.70517     -3015.5832     -51432.325      163.50796     -51268.817      2139.7444      2.51792        14.966808      12.991595      11.004498    
      8000   274.70701      7770.542      -51422.055      131.83476     -51290.221      2108.796       2.5548727      14.907402      12.905705      10.961017    
Loop time of 2.04897 on 1 procs for 4000 steps with 162 atoms

Performance: 84.335 ns/day, 0.285 hours/ns, 1952.198 timesteps/s, 316.256 katom-step/s
86.0% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1.5046     | 1.5046     | 1.5046     |   0.0 | 73.43
Bond    | 0.00031695 | 0.00031695 | 0.00031695 |   0.0 |  0.02
Kspace  | 0.44884    | 0.44884    | 0.44884    |   0.0 | 21.91
Neigh   | 0.0076142  | 0.0076142  | 0.0076142  |   0.0 |  0.37
Comm    | 0.049639   | 0.049639   | 0.049639   |   0.0 |  2.42
Output  | 3.4167e-05 | 3.4167e-05 | 3.4167e-05 |   0.0 |  0.00
Modify  | 0.031712   | 0.031712   | 0.031712   |   0.0 |  1.55
Other   |            | 0.006228   |            |       |  0.30

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4101 ave        4101 max        4101 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          44552 ave       44552 max       44552 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 44552
Ave neighs/atom = 275.01235
Ave special neighs/atom = 0
Neighbor list builds = 3
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28739841
  estimated absolute RMS force accuracy = 0.036884559
  estimated relative force accuracy = 0.00011107675
  KSpace vectors: actual max1d max3d = 135 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28739841
  estimated absolute RMS force accuracy = 0.036884559
  estimated relative force accuracy = 0.00011107675
  KSpace vectors: actual max1d max3d = 135 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 15.01 | 15.01 | 15.01 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   274.70701      7772.4505     -51422.049      131.83476     -51290.214      2108.796       2.5548727      14.907402      12.905705      10.961017    
      9000   282.26706     -13069.1       -51426.525      135.4629      -51291.062      2149.1988      2.5068436      15.010162      12.964576      11.044165    
     10000   295.44671      10040.359     -51436.767      141.78795     -51294.979      2108.9695      2.5546624      14.910924      12.916054      10.95055     
     11000   317.21656     -9256.4421     -51427.984      152.23553     -51275.748      2142.8363      2.5142869      14.967187      12.993566      11.018448    
     12000   327.28396      587.11226     -51421.586      157.06698     -51264.519      2123.8095      2.5368119      14.921492      12.963335      10.979602    
Loop time of 1003 on 1 procs for 4000 steps with 162 atoms

Performance: 0.172 ns/day, 139.306 hours/ns, 3.988 timesteps/s, 646.060 atom-step/s
0.2% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1002.2     | 1002.2     | 1002.2     |   0.0 | 99.92
Bond    | 0.0011435  | 0.0011435  | 0.0011435  |   0.0 |  0.00
Kspace  | 0.63167    | 0.63167    | 0.63167    |   0.0 |  0.06
Neigh   | 0.0029135  | 0.0029135  | 0.0029135  |   0.0 |  0.00
Comm    | 0.069853   | 0.069853   | 0.069853   |   0.0 |  0.01
Output  | 3.8167e-05 | 3.8167e-05 | 3.8167e-05 |   0.0 |  0.00
Modify  | 0.044546   | 0.044546   | 0.044546   |   0.0 |  0.00
Other   |            | 0.009004   |            |       |  0.00

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4284 ave        4284 max        4284 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          45816 ave       45816 max       45816 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 45816
Ave neighs/atom = 282.81481
Ave special neighs/atom = 0
Neighbor list builds = 2
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28733669
  estimated absolute RMS force accuracy = 0.037018445
  estimated relative force accuracy = 0.00011147995
  KSpace vectors: actual max1d max3d = 132 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28733669
  estimated absolute RMS force accuracy = 0.037018445
  estimated relative force accuracy = 0.00011147995
  KSpace vectors: actual max1d max3d = 132 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 15.01 | 15.01 | 15.01 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   327.28396      587.19963     -51421.586      157.06698     -51264.519      2123.8095      2.5368119      14.921492      12.963335      10.979602    
     13000   284.13438      5221.1071     -51417.308      136.35905     -51280.949      2114.6988      2.5477412      14.881013      12.941156      10.981027    
     14000   326.08899     -3861.0338     -51423.256      156.4935      -51266.763      2138.4027      2.5194998      14.99904       12.967622      10.994252    
     15000   312.39106     -3680.8657     -51435.695      149.91972     -51285.775      2129.914       2.5295412      14.951454      12.927532      11.019528    
     16000   311.93532      19172.532     -51443.381      149.70101     -51293.68       2105.5518      2.5588092      14.910666      12.908173      10.939667    
Loop time of 2.23052 on 1 procs for 4000 steps with 162 atoms

Performance: 77.471 ns/day, 0.310 hours/ns, 1793.305 timesteps/s, 290.515 katom-step/s
87.8% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1.6394     | 1.6394     | 1.6394     |   0.0 | 73.50
Bond    | 0.00037887 | 0.00037887 | 0.00037887 |   0.0 |  0.02
Kspace  | 0.48566    | 0.48566    | 0.48566    |   0.0 | 21.77
Neigh   | 0.0091997  | 0.0091997  | 0.0091997  |   0.0 |  0.41
Comm    | 0.055557   | 0.055557   | 0.055557   |   0.0 |  2.49
Output  | 4.1459e-05 | 4.1459e-05 | 4.1459e-05 |   0.0 |  0.00
Modify  | 0.03375    | 0.03375    | 0.03375    |   0.0 |  1.51
Other   |            | 0.006543   |            |       |  0.29

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4254 ave        4254 max        4254 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          45317 ave       45317 max       45317 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 45317
Ave neighs/atom = 279.73457
Ave special neighs/atom = 0
Neighbor list builds = 3
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2874118
  estimated absolute RMS force accuracy = 0.036778543
  estimated relative force accuracy = 0.00011075749
  KSpace vectors: actual max1d max3d = 133 6 1098
                  kxmax kymax kzmax  = 4 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2874118
  estimated absolute RMS force accuracy = 0.036778543
  estimated relative force accuracy = 0.00011075749
  KSpace vectors: actual max1d max3d = 133 6 1098
                  kxmax kymax kzmax  = 4 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.57 | 16.57 | 16.57 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   311.93532      19172.289     -51443.382      149.70101     -51293.681      2105.5518      2.5588092      14.910666      12.908173      10.939667    
     17000   314.25079     -13746.447     -51429.548      150.81223     -51278.736      2144.8692      2.5119039      14.974013      12.988055      11.028552    
     18000   302.30388     -7999.659      -51406.173      145.07878     -51261.095      2139.2984      2.5184449      14.946583      12.978615      11.02811     
     19000   313.49966      9120.5714     -51423.867      150.45175     -51273.415      2127.4398      2.532483       14.966662      12.934002      10.990043    
     20000   293.82081      2469.3437     -51428.831      141.00767     -51287.824      2129.5291      2.5299984      14.95498       12.926545      11.015781    
Loop time of 685.815 on 1 procs for 4000 steps with 162 atoms

Performance: 0.252 ns/day, 95.252 hours/ns, 5.832 timesteps/s, 944.861 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 685.09     | 685.09     | 685.09     |   0.0 | 99.89
Bond    | 0.0011375  | 0.0011375  | 0.0011375  |   0.0 |  0.00
Kspace  | 0.59369    | 0.59369    | 0.59369    |   0.0 |  0.09
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.075883   | 0.075883   | 0.075883   |   0.0 |  0.01
Output  | 0.00013946 | 0.00013946 | 0.00013946 |   0.0 |  0.00
Modify  | 0.044608   | 0.044608   | 0.044608   |   0.0 |  0.01
Other   |            | 0.007307   |            |       |  0.00

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4317 ave        4317 max        4317 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          45758 ave       45758 max       45758 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 45758
Ave neighs/atom = 282.45679
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28731329
  estimated absolute RMS force accuracy = 0.037358845
  estimated relative force accuracy = 0.00011250505
  KSpace vectors: actual max1d max3d = 134 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28731329
  estimated absolute RMS force accuracy = 0.037358845
  estimated relative force accuracy = 0.00011250505
  KSpace vectors: actual max1d max3d = 134 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 15.01 | 15.01 | 15.01 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   293.82081      2469.5066     -51428.831      141.00767     -51287.823      2129.5291      2.5299984      14.95498       12.926545      11.015781    
     21000   283.82302      4736.8968     -51424.315      136.20963     -51288.105      2127.429       2.5324959      15.024762      12.919325      10.959927    
     22000   300.84151     -2079.4445     -51423.133      144.37698     -51278.756      2133.609       2.5251605      14.977027      12.918313      11.027661    
     23000   305.58621     -4521.5268     -51413.585      146.65401     -51266.931      2132.9219      2.525974       14.943938      13.015783      10.965782    
     24000   272.94694     -5470.3009     -51436.877      130.99008     -51305.886      2138.3574      2.5195532      14.936972      12.949061      11.055526    
Loop time of 1.80006 on 1 procs for 4000 steps with 162 atoms

Performance: 95.997 ns/day, 0.250 hours/ns, 2222.151 timesteps/s, 359.988 katom-step/s
93.0% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1.3238     | 1.3238     | 1.3238     |   0.0 | 73.54
Bond    | 0.00025657 | 0.00025657 | 0.00025657 |   0.0 |  0.01
Kspace  | 0.40023    | 0.40023    | 0.40023    |   0.0 | 22.23
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.042942   | 0.042942   | 0.042942   |   0.0 |  2.39
Output  | 3.2124e-05 | 3.2124e-05 | 3.2124e-05 |   0.0 |  0.00
Modify  | 0.027485   | 0.027485   | 0.027485   |   0.0 |  1.53
Other   |            | 0.005325   |            |       |  0.30

Nlocal:            162 ave         162 max         162 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           4206 ave        4206 max        4206 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          45060 ave       45060 max       45060 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 45060
Ave neighs/atom = 278.14815
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28727729
  estimated absolute RMS force accuracy = 0.03755856
  estimated relative force accuracy = 0.00011310649
  KSpace vectors: actual max1d max3d = 133 6 1098
                  kxmax kymax kzmax  = 4 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28727729
  estimated absolute RMS force accuracy = 0.03755856
  estimated relative force accuracy = 0.00011310649
  KSpace vectors: actual max1d max3d = 133 6 1098
                  kxmax kymax kzmax  = 4 6 3
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 0:44:06
