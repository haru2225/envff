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
  triclinic box = (0 0 0) to (15.831 18.28 19.2006) with tilt (0 -3.7322 0)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  480 atoms
  scanning bonds ...
  1 = max bonds/atom
  scanning angles ...
  2 = max angles/atom
  triclinic box = (0 0 0) to (15.831 18.28 19.2006) with tilt (0 -3.7322 0)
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
pair_coeff 1 1 9.0298e-06 4.906179241  # feo
pair_coeff 2 2 0 0  # ho
pair_coeff 3 3 0.1554 3.165541325  # ob
pair_coeff 4 4 0.1554 3.165541325  # oh
pair_coeff 5 5 1.8405e-06 3.302027009  # st
bond_coeff 1 554.1349 1  # oh-ho
angle_coeff 1 30 109.47  # X-oh-ho
kspace_style pppm 1.0e-5
kspace_style ewald 1.0e-4
change_box all triclinic
Changing box ...
  triclinic box = (0 0 0) to (15.831 18.28 19.2006) with tilt (0 -3.7322 0)
thermo_style custom step temp press pe ke etotal vol density lx ly lz
thermo 1000
fix relax all box/relax tri 1.0 vmax 0.001
min_style cg
minimize 1.0e-6 1.0e-6 5000 50000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28477596
  estimated absolute RMS force accuracy = 0.036888143
  estimated relative force accuracy = 0.00011108755
  KSpace vectors: actual max1d max3d = 368 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 12
  ghost atom cutoff = 12
  binsize = 6, bins = 4 4 4
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut/coul/long, perpetual
      attributes: half, newton on
      pair build: half/bin/newton/tri
      stencil: half/bin/3d/tri
      bin: standard
WARNING: Energy due to 6 extra global DOFs will be included in minimizer energies
 (src/min.cpp:224)
Per MPI rank memory allocation (min/avg/max) = 18.79 | 18.79 | 18.79 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   0              358317.66     -101739.63      0             -101739.63      5556.4747      2.9983305      15.831         18.28          19.2006      
       805   0              543.27485     -111777.42      0             -111777.42      6240.7886      2.6695581      15.915452      18.227936      21.512109    
Loop time of 981.051 on 1 procs for 805 steps with 480 atoms

0.4% CPU use with 1 MPI tasks x no OpenMP threads

Minimization stats:
  Stopping criterion = energy tolerance
  Energy initial, next-to-last, final = 
     -101739.632593987  -111777.389642417  -111777.411437141
  Force two-norm initial, final = 66185.961 289.63048
  Force max component initial, final = 42072.603 110.18688
  Final line search alpha, max atom move = 2.5938673e-07 2.8581015e-05
  Iterations, force evaluations = 805 813

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 979.6      | 979.6      | 979.6      |   0.0 | 99.85
Bond    | 0.0059976  | 0.0059976  | 0.0059976  |   0.0 |  0.00
Kspace  | 1.1999     | 1.1999     | 1.1999     |   0.0 |  0.12
Neigh   | 0.12008    | 0.12008    | 0.12008    |   0.0 |  0.01
Comm    | 0.02301    | 0.02301    | 0.02301    |   0.0 |  0.00
Output  | 0          | 0          | 0          |   0.0 |  0.00
Modify  | 0          | 0          | 0          |   0.0 |  0.00
Other   |            | 0.1004     |            |       |  0.01

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5048 ave        5048 max        5048 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         134760 ave      134760 max      134760 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 134760
Ave neighs/atom = 280.75
Ave special neighs/atom = 0.2
Neighbor list builds = 12
Dangerous builds = 0
unfix relax
reset_timestep 0
velocity all create 300 4928459 mom yes rot no dist gaussian
timestep 0.5
fix md all nvt temp 300 300 100.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28375453
  estimated absolute RMS force accuracy = 0.033877495
  estimated relative force accuracy = 0.00010202107
  KSpace vectors: actual max1d max3d = 405 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.67 | 17.67 | 17.67 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
         0   300            3676.8758     -111777.49      428.3424      -111349.15      6240.7886      2.6695581      15.915452      18.227936      21.512109    
      1000   297.91283      7367.8954     -112313.61      425.36232     -111888.24      6240.7886      2.6695581      15.915452      18.227936      21.512109    
      2000   315.70378      7411.792      -112292.93      450.76439     -111842.17      6240.7886      2.6695581      15.915452      18.227936      21.512109    
      3000   293.63654      1680.3364     -112253.05      419.25661     -111833.79      6240.7886      2.6695581      15.915452      18.227936      21.512109    
      4000   298.1541       7891.3717     -112299.21      425.70681     -111873.51      6240.7886      2.6695581      15.915452      18.227936      21.512109    
Loop time of 2117.37 on 1 procs for 4000 steps with 480 atoms

Performance: 0.082 ns/day, 294.079 hours/ns, 1.889 timesteps/s, 906.786 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1046.5     | 1046.5     | 1046.5     |   0.0 | 49.43
Bond    | 0.021799   | 0.021799   | 0.021799   |   0.0 |  0.00
Kspace  | 1070.4     | 1070.4     | 1070.4     |   0.0 | 50.55
Neigh   | 0.29376    | 0.29376    | 0.29376    |   0.0 |  0.01
Comm    | 0.082344   | 0.082344   | 0.082344   |   0.0 |  0.00
Output  | 4.7917e-05 | 4.7917e-05 | 4.7917e-05 |   0.0 |  0.00
Modify  | 0.027734   | 0.027734   | 0.027734   |   0.0 |  0.00
Other   |            | 0.01064    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5242 ave        5242 max        5242 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         133062 ave      133062 max      133062 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 133062
Ave neighs/atom = 277.2125
Ave special neighs/atom = 0.2
Neighbor list builds = 43
Dangerous builds = 0
unfix md
fix md all npt temp 300 300 100.0 tri 1.0 1.0 1000.0
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28375453
  estimated absolute RMS force accuracy = 0.033877495
  estimated relative force accuracy = 0.00010202107
  KSpace vectors: actual max1d max3d = 405 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.68 | 17.68 | 17.68 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      4000   298.1541       7891.3717     -112299.21      425.70681     -111873.51      6240.7886      2.6695581      15.915452      18.227936      21.512109    
      5000   294.98686      1094.0384     -112324.35      421.18461     -111903.16      6173.8208      2.6985149      15.907863      18.308786      21.197402    
      6000   289.52878      904.8182      -112365.16      413.39151     -111951.77      5739.0255      2.9029576      15.901298      18.278376      19.745493    
      7000   301.52131      2979.085      -112380.37      430.51454     -111949.86      5689.2281      2.928367       15.92809       18.254505      19.56679     
      8000   301.05853     -345.0712      -112343.02      429.85379     -111913.17      5730.1304      2.907464       15.890623      18.326702      19.676111    
Loop time of 947.438 on 1 procs for 4000 steps with 480 atoms

Performance: 0.182 ns/day, 131.589 hours/ns, 4.222 timesteps/s, 2.027 katom-step/s
1.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 11.201     | 11.201     | 11.201     |   0.0 |  1.18
Bond    | 0.043331   | 0.043331   | 0.043331   |   0.0 |  0.00
Kspace  | 935.58     | 935.58     | 935.58     |   0.0 | 98.75
Neigh   | 0.28404    | 0.28404    | 0.28404    |   0.0 |  0.03
Comm    | 0.15299    | 0.15299    | 0.15299    |   0.0 |  0.02
Output  | 6.2541e-05 | 6.2541e-05 | 6.2541e-05 |   0.0 |  0.00
Modify  | 0.15686    | 0.15686    | 0.15686    |   0.0 |  0.02
Other   |            | 0.01628    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5908 ave        5908 max        5908 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         145287 ave      145287 max      145287 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 145287
Ave neighs/atom = 302.68125
Ave special neighs/atom = 0.2
Neighbor list builds = 28
Dangerous builds = 0
write_data frames/frame_1.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28450567
  estimated absolute RMS force accuracy = 0.033890325
  estimated relative force accuracy = 0.00010205971
  KSpace vectors: actual max1d max3d = 374 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28450567
  estimated absolute RMS force accuracy = 0.033890325
  estimated relative force accuracy = 0.00010205971
  KSpace vectors: actual max1d max3d = 374 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.68 | 17.68 | 17.68 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
      8000   301.05853     -342.654       -112342.99      429.85379     -111913.13      5730.1304      2.907464       15.890623      18.326702      19.676111    
      9000   303.86697      1875.387      -112344.69      433.86369     -111910.82      5681.782       2.9322046      15.931462      18.297436      19.491205    
     10000   288.0803       3839.0329     -112359.02      411.32336     -111947.7       5613.8222      2.9677013      15.902413      18.296822      19.293898    
     11000   286.59139     -1631.9154     -112371.16      409.19749     -111961.96      5667.1667      2.9397667      15.936292      18.336906      19.393342    
     12000   310.66851      6184.4933     -112350.99      443.57498     -111907.41      5637.7455      2.9551081      15.872033      18.257981      19.454504    
Loop time of 18.9132 on 1 procs for 4000 steps with 480 atoms

Performance: 9.136 ns/day, 2.627 hours/ns, 211.492 timesteps/s, 101.516 katom-step/s
82.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 11.654     | 11.654     | 11.654     |   0.0 | 61.62
Bond    | 0.047202   | 0.047202   | 0.047202   |   0.0 |  0.25
Kspace  | 6.5246     | 6.5246     | 6.5246     |   0.0 | 34.50
Neigh   | 0.33903    | 0.33903    | 0.33903    |   0.0 |  1.79
Comm    | 0.1654     | 0.1654     | 0.1654     |   0.0 |  0.87
Output  | 6.8876e-05 | 6.8876e-05 | 6.8876e-05 |   0.0 |  0.00
Modify  | 0.16557    | 0.16557    | 0.16557    |   0.0 |  0.88
Other   |            | 0.01761    |            |       |  0.09

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5911 ave        5911 max        5911 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         146871 ave      146871 max      146871 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 146871
Ave neighs/atom = 305.98125
Ave special neighs/atom = 0.2
Neighbor list builds = 28
Dangerous builds = 0
write_data frames/frame_2.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28464846
  estimated absolute RMS force accuracy = 0.038205082
  estimated relative force accuracy = 0.00011505347
  KSpace vectors: actual max1d max3d = 365 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28464846
  estimated absolute RMS force accuracy = 0.038205082
  estimated relative force accuracy = 0.00011505347
  KSpace vectors: actual max1d max3d = 365 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     12000   310.66851      6185.0725     -112350.98      443.57498     -111907.4       5637.7455      2.9551081      15.872033      18.257981      19.454504    
     13000   307.45065     -8570.3266     -112346.84      438.9805      -111907.86      5676.1257      2.9351266      15.973333      18.314417      19.402754    
     14000   297.77243      271.92728     -112336.55      425.16186     -111911.39      5617.8865      2.9655543      15.918075      18.328756      19.255261    
     15000   308.65728      1059.0028     -112374.11      440.70334     -111933.41      5612.5259      2.9683868      15.886997      18.272049      19.334338    
     16000   294.082       -1487.7701     -112363.34      419.89264     -111943.45      5664.2851      2.9412622      15.937509      18.301531      19.419464    
Loop time of 2085.98 on 1 procs for 4000 steps with 480 atoms

Performance: 0.083 ns/day, 289.719 hours/ns, 1.918 timesteps/s, 920.431 atom-step/s
0.7% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 10.597     | 10.597     | 10.597     |   0.0 |  0.51
Bond    | 0.039345   | 0.039345   | 0.039345   |   0.0 |  0.00
Kspace  | 2074.7     | 2074.7     | 2074.7     |   0.0 | 99.46
Neigh   | 0.28173    | 0.28173    | 0.28173    |   0.0 |  0.01
Comm    | 0.14804    | 0.14804    | 0.14804    |   0.0 |  0.01
Output  | 6.3417e-05 | 6.3417e-05 | 6.3417e-05 |   0.0 |  0.00
Modify  | 0.15935    | 0.15935    | 0.15935    |   0.0 |  0.01
Other   |            | 0.01764    |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5908 ave        5908 max        5908 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         147191 ave      147191 max      147191 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 147191
Ave neighs/atom = 306.64792
Ave special neighs/atom = 0.2
Neighbor list builds = 21
Dangerous builds = 0
write_data frames/frame_3.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28460721
  estimated absolute RMS force accuracy = 0.038008286
  estimated relative force accuracy = 0.00011446082
  KSpace vectors: actual max1d max3d = 362 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28460721
  estimated absolute RMS force accuracy = 0.038008286
  estimated relative force accuracy = 0.00011446082
  KSpace vectors: actual max1d max3d = 362 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 16.13 | 16.13 | 16.13 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     16000   294.082       -1487.8713     -112363.34      419.89264     -111943.45      5664.2851      2.9412622      15.937509      18.301531      19.419464    
     17000   300.5815       6301.6784     -112351.09      429.17267     -111921.92      5628.7674      2.9598216      15.903262      18.285825      19.355862    
     18000   310.23499     -6987.363      -112349.41      442.95601     -111906.45      5617.4524      2.9657835      15.978241      18.286885      19.225193    
     19000   300.99056      6129.844      -112360.35      429.75673     -111930.59      5646.2198      2.9506729      15.928467      18.269611      19.402357    
     20000   299.61067      1784.7491     -112350.54      427.78652     -111922.75      5705.0327      2.9202545      15.920401      18.263005      19.621486    
Loop time of 2002.43 on 1 procs for 4000 steps with 480 atoms

Performance: 0.086 ns/day, 278.115 hours/ns, 1.998 timesteps/s, 958.837 atom-step/s
0.5% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1061.7     | 1061.7     | 1061.7     |   0.0 | 53.02
Bond    | 0.025873   | 0.025873   | 0.025873   |   0.0 |  0.00
Kspace  | 940.28     | 940.28     | 940.28     |   0.0 | 46.96
Neigh   | 0.22432    | 0.22432    | 0.22432    |   0.0 |  0.01
Comm    | 0.10081    | 0.10081    | 0.10081    |   0.0 |  0.01
Output  | 5.125e-05  | 5.125e-05  | 5.125e-05  |   0.0 |  0.00
Modify  | 0.10446    | 0.10446    | 0.10446    |   0.0 |  0.01
Other   |            | 0.012      |            |       |  0.00

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5896 ave        5896 max        5896 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         145726 ave      145726 max      145726 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 145726
Ave neighs/atom = 303.59583
Ave special neighs/atom = 0.2
Neighbor list builds = 26
Dangerous builds = 0
write_data frames/frame_4.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28454423
  estimated absolute RMS force accuracy = 0.033817381
  estimated relative force accuracy = 0.00010184004
  KSpace vectors: actual max1d max3d = 367 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
run 4000
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28454423
  estimated absolute RMS force accuracy = 0.033817381
  estimated relative force accuracy = 0.00010184004
  KSpace vectors: actual max1d max3d = 367 6 1098
                  kxmax kymax kzmax  = 5 5 6
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Per MPI rank memory allocation (min/avg/max) = 17.68 | 17.68 | 17.68 Mbytes
   Step          Temp          Press          PotEng         KinEng         TotEng         Volume        Density           Lx             Ly             Lz      
     20000   299.61067      1784.7083     -112350.54      427.78652     -111922.75      5705.0327      2.9202545      15.920401      18.263005      19.621486    
     21000   296.46643     -280.92894     -112342.37      423.29715     -111919.07      5637.1378      2.9554267      15.896367      18.305951      19.371733    
     22000   296.61137      5743.4092     -112340.85      423.50409     -111917.34      5568.0222      2.9921123      15.937029      18.290219      19.101817    
     23000   303.57938      2581.7158     -112343.53      433.45307     -111910.08      5677.0208      2.9346638      15.899242      18.28276       19.530003    
     24000   300.66327     -3828.3572     -112365.99      429.28942     -111936.7       5694.0093      2.925908       15.89683       18.35299       19.51645     
Loop time of 3034.29 on 1 procs for 4000 steps with 480 atoms

Performance: 0.057 ns/day, 421.429 hours/ns, 1.318 timesteps/s, 632.768 atom-step/s
0.4% CPU use with 1 MPI tasks x no OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 1000.3     | 1000.3     | 1000.3     |   0.0 | 32.97
Bond    | 0.030886   | 0.030886   | 0.030886   |   0.0 |  0.00
Kspace  | 978.63     | 978.63     | 978.63     |   0.0 | 32.25
Neigh   | 0.20963    | 0.20963    | 0.20963    |   0.0 |  0.01
Comm    | 0.1045     | 0.1045     | 0.1045     |   0.0 |  0.00
Output  | 5.475e-05  | 5.475e-05  | 5.475e-05  |   0.0 |  0.00
Modify  | 0.11282    | 0.11282    | 0.11282    |   0.0 |  0.00
Other   |            | 1055       |            |       | 34.77

Nlocal:            480 ave         480 max         480 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           5841 ave        5841 max        5841 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         147353 ave      147353 max      147353 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 147353
Ave neighs/atom = 306.98542
Ave special neighs/atom = 0.2
Neighbor list builds = 24
Dangerous builds = 0
write_data frames/frame_5.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28456123
  estimated absolute RMS force accuracy = 0.038666885
  estimated relative force accuracy = 0.00011644418
  KSpace vectors: actual max1d max3d = 367 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
write_data final.data
System init for write_data ...
Ewald initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = 0.28456123
  estimated absolute RMS force accuracy = 0.038666885
  estimated relative force accuracy = 0.00011644418
  KSpace vectors: actual max1d max3d = 367 5 665
                  kxmax kymax kzmax  = 5 5 5
Generated 10 of 10 mixed pair_coeff terms from arithmetic mixing rule
Total wall time: 3:06:27
