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
  triclinic box = (0 0 0) to (15.533864 12.769467 11.899327) with tilt (8.8454291 8.8454289 4.6330832)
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
  read_data CPU = 0.002 seconds
pair_coeff 1 1 1.3298e-06 4.271235724  # ao
pair_coeff 2 2 0.1554 3.165541325  # ob
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  triclinic box = (0 0 0) to (15.533864 12.769467 11.899327) with tilt (8.8454291 8.8454289 4.6330832)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2858526
  estimated absolute RMS force accuracy = 0.037766013
  estimated relative force accuracy = 0.00011373123
  KSpace vectors: actual max1d max3d = 184 7 1687
                  kxmax kymax kzmax  = 4 6 7
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 6 3 2
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 19.89 | 19.89 | 19.89 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              111679.97     -58824.444      0             -58824.444      2360.3405      3.8734989      15.533864      12.769467      11.899327    
        68   0              1395.2833     -58957.444      0             -58957.444      2448.6649      3.7337802      15.770551      12.913398      12.023806    
Loop time of 0.334522 on 1 procs for 68 steps with 270 atoms

76.0% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -58824.4441867401  -58957.4147995073  -58957.4424080563
  Force two-norm initial, final = 6684.5706 108.61641
  Force max component initial, final = 4000.6271 52.418129
  Final line search alpha, max atom move = 2.1322723e-05 0.0011176973
  Iterations, force evaluations = 68 76

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.2674     | 0.2674     | 0.2674     |   0.0 | 79.93
Bond    | 2.6164e-05 | 2.6164e-05 | 2.6164e-05 |   0.0 |  0.01
Kspace  | 0.043318   | 0.043318   | 0.043318   |   0.0 | 12.95
Neigh   | 0.0068994  | 0.0068994  | 0.0068994  |   0.0 |  2.06
Comm    | 0.0042064  | 0.0042064  | 0.0042064  |   0.0 |  1.26
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.01268    |            |       |  3.79

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         109566 ave      109566 max      109566 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 109566
Ave neighs/atom = 405.8
Ave special neighs/atom = 0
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
  G vector (1/distance) = 0.28553112
  estimated absolute RMS force accuracy = 0.033212796
  estimated relative force accuracy = 0.00010001935
  KSpace vectors: actual max1d max3d = 189 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.33 | 20.33 | 20.33 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            5872.8949     -58957.527      240.55137     -58716.976      2448.6649      3.7337802      15.770551      12.913398      12.023806    
      1000   311.52085      31019.376     -58721.532      249.78922     -58471.742      2448.6649      3.7337802      15.770551      12.913398      12.023806    
      2000   277.08653      30119.905     -58727.596      222.17848     -58505.418      2448.6649      3.7337802      15.770551      12.913398      12.023806    
      3000   291.31955      32684.43      -58733.217      233.59106     -58499.626      2448.6649      3.7337802      15.770551      12.913398      12.023806    
      4000   278.91716      34690.217     -58713.513      223.64635     -58489.867      2448.6649      3.7337802      15.770551      12.913398      12.023806    
Loop time of 1037.32 on 1 procs for 4000 steps with 270 atoms

Performance: 0.167 ns/day, 144.072 hours/ns, 3.856 timesteps/s, 1.041 katom-step/s
0.8% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1035.2     | 1035.2     | 1035.2     |   0.0 | 99.79
Bond    | 0.0012942  | 0.0012942  | 0.0012942  |   0.0 |  0.00
Kspace  | 1.9458     | 1.9458     | 1.9458     |   0.0 |  0.19
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.1701     | 0.1701     | 0.1701     |   0.0 |  0.02
Output  | 0.00015171 | 0.00015171 | 0.00015171 |   0.0 |  0.00
Modify  | 0.026935   | 0.026935   | 0.026935   |   0.0 |  0.00
Other   |            | 0.01393    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         109674 ave      109674 max      109674 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 109674
Ave neighs/atom = 406.2
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28553112
  estimated absolute RMS force accuracy = 0.033212796
  estimated relative force accuracy = 0.00010001935
  KSpace vectors: actual max1d max3d = 189 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.35 | 20.35 | 20.35 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   278.91716      34690.217     -58713.513      223.64635     -58489.867      2448.6649      3.7337802      15.770551      12.913398      12.023806    
      5000   307.62925      21012.225     -58726.208      246.66879     -58479.54       2464.6828      3.7095144      15.784554      12.955785      12.052162    
      6000   324.51528      15008.984     -58724.071      260.20865     -58463.862      2472.54        3.6977264      15.812109      12.946185      12.078465    
      7000   294.40443      410.44141     -58715.824      236.06463     -58479.759      2486.2581      3.6773239      15.857014      12.95312       12.104598    
      8000   267.76954     -2297.9451     -58710.818      214.70776     -58496.11       2490.8466      3.6705498      15.886064      12.970142      12.088876    
Loop time of 1049.02 on 1 procs for 4000 steps with 270 atoms

Performance: 0.165 ns/day, 145.697 hours/ns, 3.813 timesteps/s, 1.030 katom-step/s
0.6% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1047.5     | 1047.5     | 1047.5     |   0.0 | 99.85
Bond    | 0.00064716 | 0.00064716 | 0.00064716 |   0.0 |  0.00
Kspace  | 1.3732     | 1.3732     | 1.3732     |   0.0 |  0.13
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.10212    | 0.10212    | 0.10212    |   0.0 |  0.01
Output  | 5.5208e-05 | 5.5208e-05 | 5.5208e-05 |   0.0 |  0.00
Modify  | 0.074897   | 0.074897   | 0.074897   |   0.0 |  0.01
Other   |            | 0.01228    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         109660 ave      109660 max      109660 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 109660
Ave neighs/atom = 406.14815
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538154
  estimated absolute RMS force accuracy = 0.03321413
  estimated relative force accuracy = 0.00010002337
  KSpace vectors: actual max1d max3d = 188 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538154
  estimated absolute RMS force accuracy = 0.03321413
  estimated relative force accuracy = 0.00010002337
  KSpace vectors: actual max1d max3d = 188 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.35 | 20.35 | 20.35 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   267.76954     -2300.6867     -58710.835      214.70776     -58496.128      2490.8466      3.6705498      15.886064      12.970142      12.088876    
      9000   295.67502     -13592.009     -58718.809      237.08343     -58481.725      2502.3732      3.6536422      15.923385      12.999628      12.088871    
     10000   302.29125     -16458.93      -58703.363      242.38858     -58460.974      2507.8237      3.6457015      15.959165      13.010761      12.077698    
     11000   274.14662     -9677.3197     -58702.34       219.82115     -58482.519      2500.8232      3.6559067      15.930031      13.005527      12.070866    
     12000   304.07755     -5996.7165     -58727.092      243.82091     -58483.272      2490.3669      3.6712567      15.903458      12.97928       12.064829    
Loop time of 1997.61 on 1 procs for 4000 steps with 270 atoms

Performance: 0.087 ns/day, 277.445 hours/ns, 2.002 timesteps/s, 540.647 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1995.9     | 1995.9     | 1995.9     |   0.0 | 99.91
Bond    | 0.00099104 | 0.00099104 | 0.00099104 |   0.0 |  0.00
Kspace  | 1.4964     | 1.4964     | 1.4964     |   0.0 |  0.07
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.11112    | 0.11112    | 0.11112    |   0.0 |  0.01
Output  | 5.2916e-05 | 5.2916e-05 | 5.2916e-05 |   0.0 |  0.00
Modify  | 0.083389   | 0.083389   | 0.083389   |   0.0 |  0.00
Other   |            | 0.01383    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         107963 ave      107963 max      107963 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 107963
Ave neighs/atom = 399.86296
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538323
  estimated absolute RMS force accuracy = 0.03321437
  estimated relative force accuracy = 0.00010002409
  KSpace vectors: actual max1d max3d = 190 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538323
  estimated absolute RMS force accuracy = 0.03321437
  estimated relative force accuracy = 0.00010002409
  KSpace vectors: actual max1d max3d = 190 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.35 | 20.35 | 20.35 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   304.07755     -5996.6842     -58727.092      243.82091     -58483.271      2490.3669      3.6712567      15.903458      12.97928       12.064829    
     13000   309.88673     -1149.3456     -58694.256      248.47893     -58445.777      2491.5265      3.6695481      15.889696      12.980202      12.080043    
     14000   285.27632      3935.8481     -58686.629      228.74537     -58457.884      2486.6067      3.6768085      15.820668      12.997847      12.092354    
     15000   304.38375      11.084059     -58727.316      244.06643     -58483.249      2484.7503      3.6795554      15.89448       12.912607      12.106609    
     16000   295.16041      1884.7467     -58717.658      236.6708      -58480.987      2482.8729      3.6823377      15.86857       12.97901       12.055219    
Loop time of 980.081 on 1 procs for 4000 steps with 270 atoms

Performance: 0.176 ns/day, 136.122 hours/ns, 4.081 timesteps/s, 1.102 katom-step/s
0.6% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 978.74     | 978.74     | 978.74     |   0.0 | 99.86
Bond    | 0.00070586 | 0.00070586 | 0.00070586 |   0.0 |  0.00
Kspace  | 1.1728     | 1.1728     | 1.1728     |   0.0 |  0.12
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.090445   | 0.090445   | 0.090445   |   0.0 |  0.01
Output  | 3.5459e-05 | 3.5459e-05 | 3.5459e-05 |   0.0 |  0.00
Modify  | 0.06693    | 0.06693    | 0.06693    |   0.0 |  0.01
Other   |            | 0.01159    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         107946 ave      107946 max      107946 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 107946
Ave neighs/atom = 399.8
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28540963
  estimated absolute RMS force accuracy = 0.033214264
  estimated relative force accuracy = 0.00010002377
  KSpace vectors: actual max1d max3d = 191 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28540963
  estimated absolute RMS force accuracy = 0.033214264
  estimated relative force accuracy = 0.00010002377
  KSpace vectors: actual max1d max3d = 191 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.35 | 20.35 | 20.35 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   295.16041      1885.3117     -58717.654      236.6708      -58480.983      2482.8729      3.6823377      15.86857       12.97901       12.055219    
     17000   337.79028      3663.8684     -58698.106      270.85305     -58427.253      2482.6709      3.6826373      15.852842      12.991845      12.054277    
     18000   311.60015      6971.5949     -58723.831      249.85281     -58473.978      2480.1187      3.6864269      15.885297      12.97473       12.033136    
     19000   296.24759      3025.9127     -58718.371      237.54255     -58480.829      2485.3402      3.6786821      15.877926      12.961235      12.076628    
     20000   303.7409      -2128.3636     -58729.97       243.55097     -58486.419      2490.3781      3.6712403      15.863782      12.963049      12.110202    
Loop time of 2054.72 on 1 procs for 4000 steps with 270 atoms

Performance: 0.084 ns/day, 285.378 hours/ns, 1.947 timesteps/s, 525.619 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 2053       | 2053       | 2053       |   0.0 | 99.91
Bond    | 0.00093191 | 0.00093191 | 0.00093191 |   0.0 |  0.00
Kspace  | 1.5282     | 1.5282     | 1.5282     |   0.0 |  0.07
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.11919    | 0.11919    | 0.11919    |   0.0 |  0.01
Output  | 5.6208e-05 | 5.6208e-05 | 5.6208e-05 |   0.0 |  0.00
Modify  | 0.082698   | 0.082698   | 0.082698   |   0.0 |  0.00
Other   |            | 0.01689    |            |       |  0.00

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         108253 ave      108253 max      108253 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 108253
Ave neighs/atom = 400.93704
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538319
  estimated absolute RMS force accuracy = 0.033213928
  estimated relative force accuracy = 0.00010002276
  KSpace vectors: actual max1d max3d = 188 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28538319
  estimated absolute RMS force accuracy = 0.033213928
  estimated relative force accuracy = 0.00010002276
  KSpace vectors: actual max1d max3d = 188 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 20.35 | 20.35 | 20.35 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   303.7409      -2128.8398     -58729.973      243.55097     -58486.422      2490.3781      3.6712403      15.863782      12.963049      12.110202    
     21000   303.78583     -1052.4055     -58706.195      243.587       -58462.608      2490.0189      3.6717698      15.836665      12.988501      12.10542     
     22000   310.84579      88.398013     -58707.187      249.24794     -58457.939      2490.1623      3.6715584      15.90053       12.962143      12.082012    
     23000   289.61567      7302.2778     -58703.358      232.22482     -58471.133      2479.2073      3.6877821      15.909285      12.946379      12.036879    
     24000   311.10454      6174.8341     -58736.402      249.45541     -58486.947      2476.8704      3.6912615      15.877731      13.005579      11.994583    
Loop time of 105.437 on 1 procs for 4000 steps with 270 atoms

Performance: 1.639 ns/day, 14.644 hours/ns, 37.937 timesteps/s, 10.243 katom-step/s
5.8% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 104        | 104        | 104        |   0.0 | 98.64
Bond    | 0.00060299 | 0.00060299 | 0.00060299 |   0.0 |  0.00
Kspace  | 1.2633     | 1.2633     | 1.2633     |   0.0 |  1.20
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.091352   | 0.091352   | 0.091352   |   0.0 |  0.09
Output  | 4.3e-05    | 4.3e-05    | 4.3e-05    |   0.0 |  0.00
Modify  | 0.069985   | 0.069985   | 0.069985   |   0.0 |  0.07
Other   |            | 0.01172    |            |       |  0.01

Nlocal:            270 ave         270 max         270 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           7020 ave        7020 max        7020 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         107978 ave      107978 max      107978 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 107978
Ave neighs/atom = 399.91852
Ave special neighs/atom = 0
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28543083
  estimated absolute RMS force accuracy = 0.033214881
  estimated relative force accuracy = 0.00010002563
  KSpace vectors: actual max1d max3d = 195 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28543083
  estimated absolute RMS force accuracy = 0.033214881
  estimated relative force accuracy = 0.00010002563
  KSpace vectors: actual max1d max3d = 195 8 2456
                  kxmax kymax kzmax  = 5 6 8
Generated 1 of 1 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 2:00:24
