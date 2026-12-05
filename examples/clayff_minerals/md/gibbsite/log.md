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
  triclinic box = (0 0 0) to (15.338187 17.501276 19.377108) with tilt (0 0 16.813736)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  672 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  2 = max angles/atom
  triclinic box = (0 0 0) to (15.338187 17.501276 19.377108) with tilt (0 0 16.813736)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  288 bonds
  reading angles ...
  576 angles
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     1 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.008 seconds
pair_coeff 1 1 1.3298e-06 4.271235724  # ao
pair_coeff 2 2 0 0  # ho
pair_coeff 3 3 0.1554 3.165541325  # oh
bond_coeff 1 554.1349 1  # oh-ho
angle_coeff 1 30 109.47  # X-oh-ho
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  triclinic box = (0 0 0) to (15.338187 17.501276 19.377108) with tilt (0 0 16.813736)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27438611
  estimated absolute RMS force accuracy = 0.033996294
  estimated relative force accuracy = 0.00010237883
  KSpace vectors: actual max1d max3d = 252 9 3429
                  kxmax kymax kzmax  = 4 5 9
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 3 6 4
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 24.64 | 24.64 | 24.64 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              145275.63     -43932.191      0             -43932.191      5201.5491      2.390573       15.338187      17.501276      19.377108    
        83   0              1.6787084     -44463.806      0             -44463.806      5619.5903      2.2127384      15.680601      17.922159      19.996392    
Loop time of 972.884 on 1 procs for 83 steps with 672 atoms

0.1% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -43932.1905847752  -44463.7866856285  -44463.8002120496
  Force two-norm initial, final = 19770.187 378.91654
  Force max component initial, final = 15059.904 74.889224
  Final line search alpha, max atom move = 1.0157855e-07 7.6071387e-06
  Iterations, force evaluations = 83 98

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 972.65     | 972.65     | 972.65     |   0.0 | 99.98
Bond    | 0.0039642  | 0.0039642  | 0.0039642  |   0.0 |  0.00
Kspace  | 0.1559     | 0.1559     | 0.1559     |   0.0 |  0.02
Neigh   | 0.049029   | 0.049029   | 0.049029   |   0.0 |  0.01
Comm    | 0.0054522  | 0.0054522  | 0.0054522  |   0.0 |  0.00
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.0182     |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           9630 ave        9630 max        9630 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         289296 ave      289296 max      289296 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 289296
Ave neighs/atom = 430.5
Ave special neighs/atom = 0.85714286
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
  G vector (1/distance) = 0.27368088
  estimated absolute RMS force accuracy = 0.034875041
  estimated relative force accuracy = 0.00010502515
  KSpace vectors: actual max1d max3d = 242 9 3429
                  kxmax kymax kzmax  = 3 5 9
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 23.51 | 23.51 | 23.51 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            4869.0581     -44464.006      600.03706     -43863.969      5619.5903      2.2127384      15.680601      17.922159      19.996392    
      1000   314.15207     -27667.176     -44064.119      628.34296     -43435.776      5619.5903      2.2127384      15.680601      17.922159      19.996392    
      2000   299.85519     -18040.837     -44082.071      599.74743     -43482.324      5619.5903      2.2127384      15.680601      17.922159      19.996392    
      3000   291.76753     -12694.296     -44083.741      583.57112     -43500.17       5619.5903      2.2127384      15.680601      17.922159      19.996392    
      4000   302.61504     -10976.764     -44106.261      605.26747     -43500.993      5619.5903      2.2127384      15.680601      17.922159      19.996392    
Loop time of 4153.22 on 1 procs for 4000 steps with 672 atoms

Performance: 0.042 ns/day, 576.837 hours/ns, 0.963 timesteps/s, 647.208 atom-step/s
0.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 3171.8     | 3171.8     | 3171.8     |   0.0 | 76.37
Bond    | 0.12511    | 0.12511    | 0.12511    |   0.0 |  0.00
Kspace  | 981.06     | 981.06     | 981.06     |   0.0 | 23.62
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.16115    | 0.16115    | 0.16115    |   0.0 |  0.00
Output  | 5.8458e-05 | 5.8458e-05 | 5.8458e-05 |   0.0 |  0.00
Modify  | 0.040565   | 0.040565   | 0.040565   |   0.0 |  0.00
Other   |            | 0.01745    |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           9764 ave        9764 max        9764 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         290424 ave      290424 max      290424 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 290424
Ave neighs/atom = 432.17857
Ave special neighs/atom = 0.85714286
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27368088
  estimated absolute RMS force accuracy = 0.034875041
  estimated relative force accuracy = 0.00010502515
  KSpace vectors: actual max1d max3d = 242 9 3429
                  kxmax kymax kzmax  = 3 5 9
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 23.53 | 23.53 | 23.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   302.61504     -10976.764     -44106.261      605.26747     -43500.993      5619.5903      2.2127384      15.680601      17.922159      19.996392    
      5000   299.48245     -2766.1948     -44170.435      599.00189     -43571.433      5331.473       2.3323166      15.483416      17.719158      19.432889    
      6000   307.55231      7295.3683     -44230.076      615.14262     -43614.933      5309.4206      2.3420038      15.539666      17.63173       19.378071    
      7000   293.57159     -9212.9595     -44207.663      587.17944     -43620.484      5398.0984      2.3035302      15.537549      17.833114      19.48189     
      8000   317.17723      8111.2553     -44177.972      634.39364     -43543.578      5279.6471      2.355211       15.468679      17.614849      19.376384    
Loop time of 959.868 on 1 procs for 4000 steps with 672 atoms

Performance: 0.180 ns/day, 133.315 hours/ns, 4.167 timesteps/s, 2.800 katom-step/s
2.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 952.51     | 952.51     | 952.51     |   0.0 | 99.23
Bond    | 0.24103    | 0.24103    | 0.24103    |   0.0 |  0.03
Kspace  | 6.3237     | 6.3237     | 6.3237     |   0.0 |  0.66
Neigh   | 0.33496    | 0.33496    | 0.33496    |   0.0 |  0.03
Comm    | 0.22067    | 0.22067    | 0.22067    |   0.0 |  0.02
Output  | 6.5875e-05 | 6.5875e-05 | 6.5875e-05 |   0.0 |  0.00
Modify  | 0.21746    | 0.21746    | 0.21746    |   0.0 |  0.02
Other   |            | 0.02343    |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           8534 ave        8534 max        8534 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         306746 ave      306746 max      306746 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 306746
Ave neighs/atom = 456.46726
Ave special neighs/atom = 0.85714286
Neighbor list builds = 15
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27425029
  estimated absolute RMS force accuracy = 0.034127096
  estimated relative force accuracy = 0.00010277274
  KSpace vectors: actual max1d max3d = 254 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27425029
  estimated absolute RMS force accuracy = 0.034127096
  estimated relative force accuracy = 0.00010277274
  KSpace vectors: actual max1d max3d = 254 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.21 | 17.21 | 17.21 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   317.17723      8126.0552     -44177.755      634.39364     -43543.362      5279.6471      2.355211       15.468679      17.614849      19.376384    
      9000   301.79824     -11282.778     -44179.567      603.63377     -43575.934      5368.4814      2.3162384      15.526154      17.753416      19.476264    
     10000   300.92089      4999.2624     -44200.751      601.87895     -43598.872      5340.4445      2.3283985      15.462124      17.750644      19.457818    
     11000   297.96645      1434.7692     -44203.748      595.96972     -43607.779      5283.4324      2.3535236      15.520468      17.49863       19.453927    
     12000   307.21639      2507.3507     -44196.11       614.47074     -43581.639      5360.8873      2.3195196      15.503468      17.747959      19.483161    
Loop time of 2096.94 on 1 procs for 4000 steps with 672 atoms

Performance: 0.082 ns/day, 291.241 hours/ns, 1.908 timesteps/s, 1.282 katom-step/s
1.1% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 2090.4     | 2090.4     | 2090.4     |   0.0 | 99.69
Bond    | 0.20154    | 0.20154    | 0.20154    |   0.0 |  0.01
Kspace  | 5.581      | 5.581      | 5.581      |   0.0 |  0.27
Neigh   | 0.32538    | 0.32538    | 0.32538    |   0.0 |  0.02
Comm    | 0.19937    | 0.19937    | 0.19937    |   0.0 |  0.01
Output  | 5.6334e-05 | 5.6334e-05 | 5.6334e-05 |   0.0 |  0.00
Modify  | 0.17033    | 0.17033    | 0.17033    |   0.0 |  0.01
Other   |            | 0.02306    |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           8436 ave        8436 max        8436 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         302963 ave      302963 max      302963 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 302963
Ave neighs/atom = 450.8378
Ave special neighs/atom = 0.85714286
Neighbor list builds = 14
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27411106
  estimated absolute RMS force accuracy = 0.03421895
  estimated relative force accuracy = 0.00010304935
  KSpace vectors: actual max1d max3d = 253 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27411106
  estimated absolute RMS force accuracy = 0.03421895
  estimated relative force accuracy = 0.00010304935
  KSpace vectors: actual max1d max3d = 253 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.21 | 17.21 | 17.21 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   307.21639      2504.1427     -44196.157      614.47074     -43581.686      5360.8873      2.3195196      15.503468      17.747959      19.483161    
     13000   298.10085     -3782.0406     -44189.482      596.23854     -43593.243      5335.1659      2.3307022      15.461181      17.815307      19.369212    
     14000   291.86358      6412.2325     -44209.035      583.76322     -43625.272      5312.1569      2.3407974      15.569046      17.591864      19.395324    
     15000   283.04236     -6291.4627     -44176.335      566.1197      -43610.215      5368.1738      2.3163711      15.543828      17.732541      19.475903    
     16000   310.42443      2626.3393     -44182.321      620.88721     -43561.434      5301.8791      2.345335       15.426269      17.682934      19.436345    
Loop time of 5033.67 on 1 procs for 4000 steps with 672 atoms

Performance: 0.034 ns/day, 699.121 hours/ns, 0.795 timesteps/s, 534.004 atom-step/s
0.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 5028.3     | 5028.3     | 5028.3     |   0.0 | 99.89
Bond    | 0.15331    | 0.15331    | 0.15331    |   0.0 |  0.00
Kspace  | 4.4894     | 4.4894     | 4.4894     |   0.0 |  0.09
Neigh   | 0.46505    | 0.46505    | 0.46505    |   0.0 |  0.01
Comm    | 0.14503    | 0.14503    | 0.14503    |   0.0 |  0.00
Output  | 7.4707e-05 | 7.4707e-05 | 7.4707e-05 |   0.0 |  0.00
Modify  | 0.12672    | 0.12672    | 0.12672    |   0.0 |  0.00
Other   |            | 0.01711    |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           8469 ave        8469 max        8469 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         303166 ave      303166 max      303166 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 303166
Ave neighs/atom = 451.13988
Ave special neighs/atom = 0.85714286
Neighbor list builds = 14
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27421198
  estimated absolute RMS force accuracy = 0.034107571
  estimated relative force accuracy = 0.00010271394
  KSpace vectors: actual max1d max3d = 236 5 665
                  kxmax kymax kzmax  = 3 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27421198
  estimated absolute RMS force accuracy = 0.034107571
  estimated relative force accuracy = 0.00010271394
  KSpace vectors: actual max1d max3d = 236 5 665
                  kxmax kymax kzmax  = 3 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.21 | 17.21 | 17.21 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   310.42443      2628.9276     -44182.283      620.88721     -43561.396      5301.8791      2.345335       15.426269      17.682934      19.436345    
     17000   302.67063     -3068.5671     -44196.374      605.37865     -43590.995      5372.5767      2.3144729      15.577797      17.730575      19.45153     
     18000   305.66119      982.87019     -44211.25       611.36013     -43599.889      5301.6848      2.345421       15.541777      17.639581      19.338598    
     19000   302.24409      2560.6405     -44223.959      604.52551     -43619.433      5326.3072      2.3345786      15.410505      17.772403      19.447474    
     20000   297.32941     -2758.4462     -44241.097      594.69555     -43646.401      5314.985       2.3395519      15.515477      17.610392      19.452163    
Loop time of 125.12 on 1 procs for 4000 steps with 672 atoms

Performance: 1.381 ns/day, 17.378 hours/ns, 31.969 timesteps/s, 21.483 katom-step/s
18.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 119.04     | 119.04     | 119.04     |   0.0 | 95.14
Bond    | 0.16908    | 0.16908    | 0.16908    |   0.0 |  0.14
Kspace  | 5.0838     | 5.0838     | 5.0838     |   0.0 |  4.06
Neigh   | 0.49565    | 0.49565    | 0.49565    |   0.0 |  0.40
Comm    | 0.16518    | 0.16518    | 0.16518    |   0.0 |  0.13
Output  | 7.1625e-05 | 7.1625e-05 | 7.1625e-05 |   0.0 |  0.00
Modify  | 0.14155    | 0.14155    | 0.14155    |   0.0 |  0.11
Other   |            | 0.01945    |            |       |  0.02

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           8516 ave        8516 max        8516 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         304929 ave      304929 max      304929 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 304929
Ave neighs/atom = 453.76339
Ave special neighs/atom = 0.85714286
Neighbor list builds = 13
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27418948
  estimated absolute RMS force accuracy = 0.034222905
  estimated relative force accuracy = 0.00010306126
  KSpace vectors: actual max1d max3d = 259 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27418948
  estimated absolute RMS force accuracy = 0.034222905
  estimated relative force accuracy = 0.00010306126
  KSpace vectors: actual max1d max3d = 259 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.21 | 17.21 | 17.21 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   297.32941     -2759.0339     -44241.106      594.69555     -43646.41       5314.985       2.3395519      15.515477      17.610392      19.452163    
     21000   295.17429      3303.7293     -44206.545      590.38505     -43616.16       5335.5973      2.3305138      15.516629      17.686495      19.442133    
     22000   301.66944      2862.3162     -44172.883      603.37615     -43569.507      5319.7692      2.3374478      15.493396      17.701726      19.396821    
     23000   299.84184     -8171.3129     -44179.124      599.72072     -43579.403      5377.3498      2.3124185      15.524976      17.771254      19.490334    
     24000   313.1024       6321.7744     -44222.07       626.24348     -43595.827      5292.517       2.3494838      15.570863      17.523201      19.397069    
Loop time of 994.903 on 1 procs for 4000 steps with 672 atoms

Performance: 0.174 ns/day, 138.181 hours/ns, 4.020 timesteps/s, 2.702 katom-step/s
2.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 988.59     | 988.59     | 988.59     |   0.0 | 99.37
Bond    | 0.18858    | 0.18858    | 0.18858    |   0.0 |  0.02
Kspace  | 5.3549     | 5.3549     | 5.3549     |   0.0 |  0.54
Neigh   | 0.41015    | 0.41015    | 0.41015    |   0.0 |  0.04
Comm    | 0.17997    | 0.17997    | 0.17997    |   0.0 |  0.02
Output  | 7.1167e-05 | 7.1167e-05 | 7.1167e-05 |   0.0 |  0.00
Modify  | 0.15607    | 0.15607    | 0.15607    |   0.0 |  0.02
Other   |            | 0.02096    |            |       |  0.00

Nlocal:            672 ave         672 max         672 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           8512 ave        8512 max        8512 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         303851 ave      303851 max      303851 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 303851
Ave neighs/atom = 452.15923
Ave special neighs/atom = 0.85714286
Neighbor list builds = 16
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2742281
  estimated absolute RMS force accuracy = 0.034273313
  estimated relative force accuracy = 0.00010321306
  KSpace vectors: actual max1d max3d = 257 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.2742281
  estimated absolute RMS force accuracy = 0.034273313
  estimated relative force accuracy = 0.00010321306
  KSpace vectors: actual max1d max3d = 257 5 665
                  kxmax kymax kzmax  = 4 5 5
Generated 3 of 3 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 3:58:56
