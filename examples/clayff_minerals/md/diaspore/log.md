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
  orthogonal box = (0 0 0) to (13.157994 18.77414 11.352072)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  384 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  3 = max angles/atom
  orthogonal box = (0 0 0) to (13.157994 18.77414 11.352072)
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
  read_data CPU = 0.002 seconds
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
  triclinic box = (0 0 0) to (13.157994 18.77414 11.352072) with tilt (0 0 0)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28128496
  estimated absolute RMS force accuracy = 0.035515079
  estimated relative force accuracy = 0.00010695261
  KSpace vectors: actual max1d max3d = 160 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 3 4 2
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 17.63 | 17.63 | 17.63 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              256599.1      -49225.444      0             -49225.444      2804.3024      3.4100588      13.157994      18.77414       11.352072    
        48   0              518.02108     -49726.174      0             -49726.174      3061.5251      3.123553       13.749541      19.1352        11.636346    
Loop time of 0.181548 on 1 procs for 48 steps with 384 atoms

100.0% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -49225.4439883544  -49726.1369357303   -49726.170505503
  Force two-norm initial, final = 19308.416 396.26073
  Force max component initial, final = 15789.231 144.34591
  Final line search alpha, max atom move = 2.1164294e-07 3.0549794e-05
  Iterations, force evaluations = 48 59

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 0.15691    | 0.15691    | 0.15691    |   0.0 | 86.43
Bond    | 0.00068337 | 0.00068337 | 0.00068337 |   0.0 |  0.38
Kspace  | 0.018488   | 0.018488   | 0.018488   |   0.0 | 10.18
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0011155  | 0.0011155  | 0.0011155  |   0.0 |  0.61
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.004348   |            |       |  2.40

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6960 ave        6960 max        6960 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         191040 ave      191040 max      191040 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 191040
Ave neighs/atom = 497.5
Ave special neighs/atom = 0.5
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
  G vector (1/distance) = 0.28050389
  estimated absolute RMS force accuracy = 0.037602161
  estimated relative force accuracy = 0.00011323779
  KSpace vectors: actual max1d max3d = 160 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.51 | 16.51 | 16.51 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            5620.7727     -49726.273      342.49507     -49383.778      3061.5251      3.123553       13.749541      19.1352        11.636346    
      1000   318.3231       9846.8961     -49491.261      363.41365     -49127.848      3061.5251      3.123553       13.749541      19.1352        11.636346    
      2000   288.28911      25395.188     -49497.896      329.12534     -49168.771      3061.5251      3.123553       13.749541      19.1352        11.636346    
      3000   272.83915      15296.612     -49494.206      311.48688     -49182.72       3061.5251      3.123553       13.749541      19.1352        11.636346    
      4000   277.0177       16585.009     -49490.826      316.25733     -49174.568      3061.5251      3.123553       13.749541      19.1352        11.636346    
Loop time of 1938.02 on 1 procs for 4000 steps with 384 atoms

Performance: 0.089 ns/day, 269.169 hours/ns, 2.064 timesteps/s, 792.563 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1936.3     | 1936.3     | 1936.3     |   0.0 | 99.91
Bond    | 0.052127   | 0.052127   | 0.052127   |   0.0 |  0.00
Kspace  | 1.5483     | 1.5483     | 1.5483     |   0.0 |  0.08
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.094842   | 0.094842   | 0.094842   |   0.0 |  0.00
Output  | 4.479e-05  | 4.479e-05  | 4.479e-05  |   0.0 |  0.00
Modify  | 0.022213   | 0.022213   | 0.022213   |   0.0 |  0.00
Other   |            | 0.01198    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         174432 ave      174432 max      174432 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 174432
Ave neighs/atom = 454.25
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28050389
  estimated absolute RMS force accuracy = 0.037602161
  estimated relative force accuracy = 0.00011323779
  KSpace vectors: actual max1d max3d = 160 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.53 | 16.53 | 16.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   277.0177       16585.009     -49490.826      316.25733     -49174.568      3061.5251      3.123553       13.749541      19.1352        11.636346    
      5000   301.26113      1993.7608     -49523.908      343.93484     -49179.973      3085.6505      3.0991313      13.600438      19.468136      11.653851    
      6000   304.65461     -4689.0612     -49515.637      347.80901     -49167.828      3112.7149      3.0721849      13.669011      19.564289      11.639604    
      7000   296.61362     -7095.3695     -49498.516      338.62902     -49159.887      3122.4691      3.0625878      13.637611      19.609825      11.675786    
      8000   292.87913      563.14281     -49504.765      334.36553     -49170.4        3131.1686      3.0540789      13.693888      19.632837      11.646532    
Loop time of 2054.07 on 1 procs for 4000 steps with 384 atoms

Performance: 0.084 ns/day, 285.288 hours/ns, 1.947 timesteps/s, 747.782 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 2052.1     | 2052.1     | 2052.1     |   0.0 | 99.90
Bond    | 0.071263   | 0.071263   | 0.071263   |   0.0 |  0.00
Kspace  | 1.6836     | 1.6836     | 1.6836     |   0.0 |  0.08
Neigh   | 0.015813   | 0.015813   | 0.015813   |   0.0 |  0.00
Comm    | 0.10166    | 0.10166    | 0.10166    |   0.0 |  0.00
Output  | 4.5166e-05 | 4.5166e-05 | 4.5166e-05 |   0.0 |  0.00
Modify  | 0.076301   | 0.076301   | 0.076301   |   0.0 |  0.00
Other   |            | 0.01311    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         170573 ave      170573 max      170573 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 170573
Ave neighs/atom = 444.20052
Ave special neighs/atom = 0.5
Neighbor list builds = 1
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28030335
  estimated absolute RMS force accuracy = 0.038203864
  estimated relative force accuracy = 0.0001150498
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 3 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28030335
  estimated absolute RMS force accuracy = 0.038203864
  estimated relative force accuracy = 0.0001150498
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 3 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.53 | 16.53 | 16.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   292.87913      562.00741     -49504.776      334.36553     -49170.41       3131.1686      3.0540789      13.693888      19.632837      11.646532    
      9000   281.47106     -11053.35      -49526.802      321.3415      -49205.46       3132.0277      3.0532412      13.672434      19.732827      11.608883    
     10000   309.12289     -1437.6576     -49508.966      352.91022     -49156.056      3115.9184      3.0690264      13.653526      19.6857        11.592855    
     11000   306.78809     -464.58658     -49488.298      350.2447      -49138.054      3112.5662      3.0723317      13.634377      19.699763      11.588368    
     12000   329.76834      1782.4386     -49500.437      376.48011     -49123.957      3113.0484      3.0718558      13.59902       19.705524      11.616901    
Loop time of 3078.2 on 1 procs for 4000 steps with 384 atoms

Performance: 0.056 ns/day, 427.528 hours/ns, 1.299 timesteps/s, 498.993 atom-step/s
0.3% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 3076.2     | 3076.2     | 3076.2     |   0.0 | 99.94
Bond    | 0.084729   | 0.084729   | 0.084729   |   0.0 |  0.00
Kspace  | 1.6781     | 1.6781     | 1.6781     |   0.0 |  0.05
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.10745    | 0.10745    | 0.10745    |   0.0 |  0.00
Output  | 5.4209e-05 | 5.4209e-05 | 5.4209e-05 |   0.0 |  0.00
Modify  | 0.086634   | 0.086634   | 0.086634   |   0.0 |  0.00
Other   |            | 0.01426    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         170327 ave      170327 max      170327 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 170327
Ave neighs/atom = 443.5599
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28035511
  estimated absolute RMS force accuracy = 0.038085516
  estimated relative force accuracy = 0.0001146934
  KSpace vectors: actual max1d max3d = 161 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28035511
  estimated absolute RMS force accuracy = 0.038085516
  estimated relative force accuracy = 0.0001146934
  KSpace vectors: actual max1d max3d = 161 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.53 | 16.53 | 16.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   329.76834      1782.5777     -49500.436      376.48011     -49123.956      3113.0484      3.0718558      13.59902       19.705524      11.616901    
     13000   309.47591      5334.4378     -49516.379      353.31324     -49163.066      3108.5779      3.0762735      13.708964      19.63326       11.54954     
     14000   304.99195      1454.4366     -49515.845      348.19413     -49167.651      3106.5183      3.0783131      13.587081      19.617741      11.654637    
     15000   303.96977     -6439.7338     -49492.506      347.02716     -49145.479      3124.7484      3.0603539      13.72226       19.594246      11.621465    
     16000   304.47202      1542.8089     -49495.445      347.60056     -49147.844      3113.7719      3.0711421      13.628402      19.556515      11.682893    
Loop time of 2005.82 on 1 procs for 4000 steps with 384 atoms

Performance: 0.086 ns/day, 278.586 hours/ns, 1.994 timesteps/s, 765.773 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 2003.9     | 2003.9     | 2003.9     |   0.0 | 99.91
Bond    | 0.066077   | 0.066077   | 0.066077   |   0.0 |  0.00
Kspace  | 1.6237     | 1.6237     | 1.6237     |   0.0 |  0.08
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.099823   | 0.099823   | 0.099823   |   0.0 |  0.00
Output  | 4.8291e-05 | 4.8291e-05 | 4.8291e-05 |   0.0 |  0.00
Modify  | 0.073279   | 0.073279   | 0.073279   |   0.0 |  0.00
Other   |            | 0.01322    |            |       |  0.00

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         171544 ave      171544 max      171544 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 171544
Ave neighs/atom = 446.72917
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28035304
  estimated absolute RMS force accuracy = 0.038471412
  estimated relative force accuracy = 0.00011585552
  KSpace vectors: actual max1d max3d = 160 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28035304
  estimated absolute RMS force accuracy = 0.038471412
  estimated relative force accuracy = 0.00011585552
  KSpace vectors: actual max1d max3d = 160 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.53 | 16.53 | 16.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   304.47202      1542.7972     -49495.445      347.60056     -49147.844      3113.7719      3.0711421      13.628402      19.556515      11.682893    
     17000   287.72528     -7193.4161     -49509.704      328.48164     -49181.222      3123.2158      3.0618556      13.708876      19.578233      11.636614    
     18000   280.28008     -1402.9659     -49487.677      319.98182     -49167.695      3112.7741      3.0721265      13.600637      19.582198      11.687643    
     19000   315.76203     -806.55513     -49506.39       360.4898      -49145.9        3111.933       3.0729569      13.716865      19.412207      11.686931    
     20000   334.26234      8414.784      -49485.661      381.61069     -49104.05       3101.8911      3.0829051      13.646304      19.407854      11.712079    
Loop time of 16.479 on 1 procs for 4000 steps with 384 atoms

Performance: 10.486 ns/day, 2.289 hours/ns, 242.733 timesteps/s, 93.209 katom-step/s
76.6% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 13.648     | 13.648     | 13.648     |   0.0 | 82.82
Bond    | 0.11759    | 0.11759    | 0.11759    |   0.0 |  0.71
Kspace  | 2.4084     | 2.4084     | 2.4084     |   0.0 | 14.62
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.16732    | 0.16732    | 0.16732    |   0.0 |  1.02
Output  | 7.2709e-05 | 7.2709e-05 | 7.2709e-05 |   0.0 |  0.00
Modify  | 0.12117    | 0.12117    | 0.12117    |   0.0 |  0.74
Other   |            | 0.01678    |            |       |  0.10

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         171393 ave      171393 max      171393 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 171393
Ave neighs/atom = 446.33594
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28038713
  estimated absolute RMS force accuracy = 0.038604403
  estimated relative force accuracy = 0.00011625601
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28038713
  estimated absolute RMS force accuracy = 0.038604403
  estimated relative force accuracy = 0.00011625601
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.53 | 16.53 | 16.53 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   334.26234      8415.046      -49485.658      381.61069     -49104.048      3101.8911      3.0829051      13.646304      19.407854      11.712079    
     21000   285.32448      8923.7498     -49503.551      325.74076     -49177.81       3096.0785      3.088693       13.667         19.466458      11.637289    
     22000   289.41448      4232.7175     -49516.405      330.41012     -49185.995      3101.1708      3.0836212      13.613317      19.560512      11.646127    
     23000   312.0258      -2301.0445     -49499.546      356.22433     -49143.322      3111.7256      3.0731617      13.625487      19.5727        11.668057    
     24000   308.73898      3318.8767     -49491.577      352.47193     -49139.106      3119.9775      3.0650336      13.670837      19.618126      11.633191    
Loop time of 16.7058 on 1 procs for 4000 steps with 384 atoms

Performance: 10.344 ns/day, 2.320 hours/ns, 239.438 timesteps/s, 91.944 katom-step/s
81.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 13.814     | 13.814     | 13.814     |   0.0 | 82.69
Bond    | 0.12592    | 0.12592    | 0.12592    |   0.0 |  0.75
Kspace  | 2.4534     | 2.4534     | 2.4534     |   0.0 | 14.69
Neigh   | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.18026    | 0.18026    | 0.18026    |   0.0 |  1.08
Output  | 6.8249e-05 | 6.8249e-05 | 6.8249e-05 |   0.0 |  0.00
Modify  | 0.1164     | 0.1164     | 0.1164     |   0.0 |  0.70
Other   |            | 0.01565    |            |       |  0.09

Nlocal:            384 ave         384 max         384 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           6744 ave        6744 max        6744 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         172060 ave      172060 max      172060 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 172060
Ave neighs/atom = 448.07292
Ave special neighs/atom = 0.5
Neighbor list builds = 0
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28033528
  estimated absolute RMS force accuracy = 0.038070137
  estimated relative force accuracy = 0.00011464709
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28033528
  estimated absolute RMS force accuracy = 0.038070137
  estimated relative force accuracy = 0.00011464709
  KSpace vectors: actual max1d max3d = 159 5 665
                  kxmax kymax kzmax  = 4 5 3
Generated 6 of 6 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 2:31:49
