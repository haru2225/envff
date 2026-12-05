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
  triclinic box = (0 0 0) to (24.586135 11.135085 11.102003) with tilt (21.920034 0 0)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  384 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  2 = max angles/atom
  triclinic box = (0 0 0) to (24.586135 11.135085 11.102003) with tilt (21.920034 0 0)
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  96 bonds
  reading angles ...
  192 angles
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     1 = max # of 1-2 neighbors
     0 = max # of 1-3 neighbors
     0 = max # of 1-4 neighbors
     1 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.005 seconds
pair_coeff 1 1 1.3298e-06 4.271235724  # ao
pair_coeff 2 2 0 0  # ho
pair_coeff 3 3 0.1554 3.165541325  # ob
pair_coeff 4 4 0.1554 3.165541325  # oh
bond_coeff 1 554.1349 1  # oh-ho
angle_coeff 1 30 109.47  # X-oh-ho
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
WARNING: Triclinic box skew is large. LAMMPS will run inefficiently. (src/domain.cpp:221)
  triclinic box = (0 0 0) to (24.586135 11.135085 11.102003) with tilt (21.920034 0 0)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28056858
  estimated absolute RMS force accuracy = 0.037399461
  estimated relative force accuracy = 0.00011262737
  KSpace vectors: actual max1d max3d = 122 8 2456
                  kxmax kymax kzmax  = 6 8 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 8 2 2
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 22.45 | 22.45 | 22.45 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              202132.41     -49595.965      0             -49595.965      3039.3811      3.1463102      24.586135      11.135085      11.102003    
        76   0             -1665.8981     -50002.18       0             -50002.18       3287.3313      2.9089967      25.314275      11.489996      11.302073    
Loop time of 0.454394 on 1 procs for 76 steps with 384 atoms

94.8% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
      -49595.964916433  -50002.1730614457  -50002.1768441895
  Force two-norm initial, final = 15801.403 290.02736
  Force max component initial, final = 10062.487 190.32537
  Final line search alpha, max atom move = 1.871922e-05 0.0035627424
  Iterations, force evaluations = 76 79

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.3617     | 0.3617     | 0.3617     |   0.0 | 79.60
Bond    | 0.0013077  | 0.0013077  | 0.0013077  |   0.0 |  0.29
Kspace  | 0.039976   | 0.039976   | 0.039976   |   0.0 |  8.80
Neigh   | 0.029399   | 0.029399   | 0.029399   |   0.0 |  6.47
Comm    | 0.0057079  | 0.0057079  | 0.0057079  |   0.0 |  1.26
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.0163     |            |       |  3.59

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:          11053 ave       11053 max       11053 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         159168 ave      159168 max      159168 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 159168
Ave neighs/atom = 414.5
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
  G vector (1/distance) = 0.27986893
  estimated absolute RMS force accuracy = 0.041483883
  estimated relative force accuracy = 0.00012492748
  KSpace vectors: actual max1d max3d = 124 8 2456
                  kxmax kymax kzmax  = 6 8 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 21.32 | 21.32 | 21.32 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            3099.6963     -50002.157      342.49507     -49659.662      3287.3313      2.9089967      25.314275      11.489996      11.302073    
      1000   285.61344      3864.6425     -49673.512      326.07065     -49347.442      3287.3313      2.9089967      25.314275      11.489996      11.302073    
      2000   289.88337      3466.9147     -49720.272      330.94542     -49389.326      3287.3313      2.9089967      25.314275      11.489996      11.302073    
      3000   310.03348      3535.9378     -49734.171      353.9498      -49380.221      3287.3313      2.9089967      25.314275      11.489996      11.302073    
      4000   296.78627     -498.23225     -49698.837      338.82612     -49360.011      3287.3313      2.9089967      25.314275      11.489996      11.302073    
Loop time of 18.8852 on 1 procs for 4000 steps with 384 atoms

Performance: 9.150 ns/day, 2.623 hours/ns, 211.806 timesteps/s, 81.334 katom-step/s
69.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 15.964     | 15.964     | 15.964     |   0.0 | 84.53
Bond    | 0.093279   | 0.093279   | 0.093279   |   0.0 |  0.49
Kspace  | 2.3754     | 2.3754     | 2.3754     |   0.0 | 12.58
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.37358    | 0.37358    | 0.37358    |   0.0 |  1.98
Output  | 6.7792e-05 | 6.7792e-05 | 6.7792e-05 |   0.0 |  0.00
Modify  | 0.051348   | 0.051348   | 0.051348   |   0.0 |  0.27
Other   |            | 0.02744    |            |       |  0.15

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:          11053 ave       11053 max       11053 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         160416 ave      160416 max      160416 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 160416
Ave neighs/atom = 417.75
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27986893
  estimated absolute RMS force accuracy = 0.041483883
  estimated relative force accuracy = 0.00012492748
  KSpace vectors: actual max1d max3d = 124 8 2456
                  kxmax kymax kzmax  = 6 8 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 21.34 | 21.34 | 21.34 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   296.78627     -498.23225     -49698.837      338.82612     -49360.011      3287.3313      2.9089967      25.314275      11.489996      11.302073    
      5000   295.12556     -3961.7076     -49703.096      336.93017     -49366.165      3284.1645      2.9118018      25.133099      11.654327      11.212221    
      6000   323.08257     -8941.8812     -49713.263      368.84729     -49344.416      3289.6347      2.9069598      25.158303      11.673433      11.201282    
      7000   323.25597     -5020.2069     -49695.908      369.04526     -49326.863      3300.3913      2.8974854      25.358735      11.609201      11.210772    
      8000   299.59443      1066.6996     -49715.969      342.03206     -49373.937      3284.4606      2.9115392      25.259246      11.651234      11.160194    
Loop time of 665.73 on 1 procs for 4000 steps with 384 atoms

Performance: 0.260 ns/day, 92.462 hours/ns, 6.008 timesteps/s, 2.307 katom-step/s
1.8% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 663.38     | 663.38     | 663.38     |   0.0 | 99.65
Bond    | 0.074317   | 0.074317   | 0.074317   |   0.0 |  0.01
Kspace  | 1.9825     | 1.9825     | 1.9825     |   0.0 |  0.30
Neigh   | 0.010699   | 0.010699   | 0.010699   |   0.0 |  0.00
Comm    | 0.16469    | 0.16469    | 0.16469    |   0.0 |  0.02
Output  | 0.00013212 | 0.00013212 | 0.00013212 |   0.0 |  0.00
Modify  | 0.10355    | 0.10355    | 0.10355    |   0.0 |  0.02
Other   |            | 0.01578    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6815 ave        6815 max        6815 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         158838 ave      158838 max      158838 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 158838
Ave neighs/atom = 413.64062
Ave special neighs/atom = 0.5
Neighbor list builds = 1
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27987674
  estimated absolute RMS force accuracy = 0.041969636
  estimated relative force accuracy = 0.00012639031
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27987674
  estimated absolute RMS force accuracy = 0.041969636
  estimated relative force accuracy = 0.00012639031
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.19 | 18.19 | 18.19 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   299.59443      1066.7496     -49715.969      342.03206     -49373.937      3284.4606      2.9115392      25.259246      11.651234      11.160194    
      9000   299.85027      3734.1943     -49723.473      342.32413     -49381.149      3284.4961      2.9115078      25.207299      11.729908      11.108306    
     10000   277.65669     -3499.1816     -49714.338      316.98682     -49397.351      3294.3131      2.9028315      25.465166      11.572108      11.179075    
     11000   291.90378      133.40425     -49737.694      333.25202     -49404.442      3298.2666      2.899352       25.271375      11.684323      11.170004    
     12000   311.71491      4502.3412     -49708.801      355.8694      -49352.932      3295.3335      2.9019326      25.244049      11.686115      11.170438    
Loop time of 17.3553 on 1 procs for 4000 steps with 384 atoms

Performance: 9.957 ns/day, 2.410 hours/ns, 230.477 timesteps/s, 88.503 katom-step/s
79.1% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 14.719     | 14.719     | 14.719     |   0.0 | 84.81
Bond    | 0.092275   | 0.092275   | 0.092275   |   0.0 |  0.53
Kspace  | 2.2034     | 2.2034     | 2.2034     |   0.0 | 12.70
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.19105    | 0.19105    | 0.19105    |   0.0 |  1.10
Output  | 6.3709e-05 | 6.3709e-05 | 6.3709e-05 |   0.0 |  0.00
Modify  | 0.13174    | 0.13174    | 0.13174    |   0.0 |  0.76
Other   |            | 0.01764    |            |       |  0.10

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6769 ave        6769 max        6769 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         159556 ave      159556 max      159556 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 159556
Ave neighs/atom = 415.51042
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984721
  estimated absolute RMS force accuracy = 0.042207027
  estimated relative force accuracy = 0.00012710521
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984721
  estimated absolute RMS force accuracy = 0.042207027
  estimated relative force accuracy = 0.00012710521
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.19 | 18.19 | 18.19 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   311.71491      4502.1245     -49708.803      355.8694      -49352.934      3295.3335      2.9019326      25.244049      11.686115      11.170438    
     13000   303.73468      9608.3194     -49701.213      346.75877     -49354.455      3273.4321      2.9213485      25.328119      11.550738      11.188984    
     14000   273.04391      9880.926      -49737.374      311.72065     -49425.653      3267.526       2.9266289      25.124453      11.647921      11.165393    
     15000   294.99363      4921.4258     -49692.532      336.77955     -49355.752      3279.7139      2.9157531      25.126944      11.645903      11.20787     
     16000   308.8189      -2453.7266     -49712.018      352.56318     -49359.455      3297.7654      2.8997926      25.265629      11.621415      11.231315    
Loop time of 16.6065 on 1 procs for 4000 steps with 384 atoms

Performance: 10.406 ns/day, 2.306 hours/ns, 240.870 timesteps/s, 92.494 katom-step/s
79.0% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 14.038     | 14.038     | 14.038     |   0.0 | 84.53
Bond    | 0.086663   | 0.086663   | 0.086663   |   0.0 |  0.52
Kspace  | 2.1129     | 2.1129     | 2.1129     |   0.0 | 12.72
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.2176     | 0.2176     | 0.2176     |   0.0 |  1.31
Output  | 6.1541e-05 | 6.1541e-05 | 6.1541e-05 |   0.0 |  0.00
Modify  | 0.1309     | 0.1309     | 0.1309     |   0.0 |  0.79
Other   |            | 0.02069    |            |       |  0.12

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6856 ave        6856 max        6856 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         158641 ave      158641 max      158641 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 158641
Ave neighs/atom = 413.1276
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984062
  estimated absolute RMS force accuracy = 0.041904666
  estimated relative force accuracy = 0.00012619466
  KSpace vectors: actual max1d max3d = 125 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984062
  estimated absolute RMS force accuracy = 0.041904666
  estimated relative force accuracy = 0.00012619466
  KSpace vectors: actual max1d max3d = 125 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.19 | 18.19 | 18.19 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   308.8189      -2453.7584     -49712.018      352.56318     -49359.455      3297.7654      2.8997926      25.265629      11.621415      11.231315    
     17000   295.06382     -1307.6311     -49717.003      336.85968     -49380.143      3280.6478      2.914923       25.20195       11.599823      11.2221      
     18000   280.03666      5754.052      -49724.454      319.70392     -49404.75       3257.3529      2.935769       24.952267      11.672403      11.183933    
     19000   312.43454      2810.2935     -49703.637      356.69098     -49346.946      3278.826       2.9165427      25.278582      11.567015      11.213582    
     20000   289.90027     -1509.1072     -49675.378      330.96472     -49344.413      3296.5984      2.9008192      25.26075       11.640957      11.210659    
Loop time of 1052.26 on 1 procs for 4000 steps with 384 atoms

Performance: 0.164 ns/day, 146.147 hours/ns, 3.801 timesteps/s, 1.460 katom-step/s
1.1% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1050       | 1050       | 1050       |   0.0 | 99.79
Bond    | 0.16808    | 0.16808    | 0.16808    |   0.0 |  0.02
Kspace  | 1.7538     | 1.7538     | 1.7538     |   0.0 |  0.17
Neigh   | 0.054906   | 0.054906   | 0.054906   |   0.0 |  0.01
Comm    | 0.16372    | 0.16372    | 0.16372    |   0.0 |  0.02
Output  | 5.45e-05   | 5.45e-05   | 5.45e-05   |   0.0 |  0.00
Modify  | 0.098921   | 0.098921   | 0.098921   |   0.0 |  0.01
Other   |            | 0.0145     |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6740 ave        6740 max        6740 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         158610 ave      158610 max      158610 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 158610
Ave neighs/atom = 413.04688
Ave special neighs/atom = 0.5
Neighbor list builds = 5
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984379
  estimated absolute RMS force accuracy = 0.041986066
  estimated relative force accuracy = 0.00012643979
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27984379
  estimated absolute RMS force accuracy = 0.041986066
  estimated relative force accuracy = 0.00012643979
  KSpace vectors: actual max1d max3d = 128 6 1098
                  kxmax kymax kzmax  = 6 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 18.19 | 18.19 | 18.19 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   289.90027     -1509.0935     -49675.377      330.96472     -49344.413      3296.5984      2.9008192      25.26075       11.640957      11.210659    
     21000   315.57755     -1976.6126     -49694.992      360.27918     -49334.713      3292.7383      2.9042198      25.196674      11.684722      11.18396     
     22000   292.52177     -862.83598     -49701.407      333.95755     -49367.449      3287.342       2.9089872      25.378013      11.605024      11.161979    
     23000   295.21425     -854.94592     -49708.54       337.03142     -49371.509      3305.3928      2.8931012      25.345357      11.679855      11.165732    
     24000   296.17652     -2646.0579     -49703.913      338.13        -49365.783      3305.3867      2.8931066      25.450982      11.650633      11.147262    
Loop time of 3089.63 on 1 procs for 4000 steps with 384 atoms

Performance: 0.056 ns/day, 429.115 hours/ns, 1.295 timesteps/s, 497.147 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 3087.7     | 3087.7     | 3087.7     |   0.0 | 99.94
Bond    | 0.06658    | 0.06658    | 0.06658    |   0.0 |  0.00
Kspace  | 1.5259     | 1.5259     | 1.5259     |   0.0 |  0.05
Neigh   | 0.053425   | 0.053425   | 0.053425   |   0.0 |  0.00
Comm    | 0.12689    | 0.12689    | 0.12689    |   0.0 |  0.00
Output  | 0.00011708 | 0.00011708 | 0.00011708 |   0.0 |  0.00
Modify  | 0.091932   | 0.091932   | 0.091932   |   0.0 |  0.00
Other   |            | 0.0182     |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6807 ave        6807 max        6807 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         159251 ave      159251 max      159251 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 159251
Ave neighs/atom = 414.71615
Ave special neighs/atom = 0.5
Neighbor list builds = 5
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27982
  estimated absolute RMS force accuracy = 0.037736309
  estimated relative force accuracy = 0.00011364177
  KSpace vectors: actual max1d max3d = 147 7 1687
                  kxmax kymax kzmax  = 7 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.27982
  estimated absolute RMS force accuracy = 0.037736309
  estimated relative force accuracy = 0.00011364177
  KSpace vectors: actual max1d max3d = 147 7 1687
                  kxmax kymax kzmax  = 7 3 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 1:21:01
