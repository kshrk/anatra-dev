#-------------------------------------------------------------------------------
proc print_title {} {
#-------------------------------------------------------------------------------

  puts "============================================================"
  puts ""
  puts "     Energy Representation : Reference Solvent System"
  puts ""
  puts "============================================================"
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc show_usage {arglist} {
#-------------------------------------------------------------------------------

  set help false
  set help [parse_arguments $arglist "-h" "flag" $help]

  if {$help} {
    puts "Usage:"
    puts "anatra erref                                                               \\"
    puts "  -stype          <structure file type (parm7 only)>                      \\"
    puts "  -sfile          <prmtop of the SOLUTION system (solute + solvents);     \\"
    puts "                   force-field parameters are taken from this file>       \\"
    puts "  -sfile_refs     <prmtop/psf of the reference system (optional);         \\"
    puts "                   if given, the selections are applied to it to get the  \\"
    puts "                   atom indices in the reference trajectory. Otherwise,   \\"
    puts "                   the reference system = solution system minus solute>   \\"
    puts "  -tintype        <reference trajectory file type>                        \\"
    puts "  -tin            <reference trajectory file name(s) (solvent only)>      \\"
    puts "  -flist_traj     <reference trajectory file list>                        \\"
    puts "  -tin_solute     <solute trajectory (e.g. in gas phase), read cyclically>\\"
    puts "  -fhead          <header of input/log/molinfo file names>                \\"
    puts "  -output_dir     <directory of the output files (engref, corref, ...)    \\"
    puts "                   created if necessary> (default: ./)                    \\"
    puts "  -sel0           <VMD selection of the solute (one molecule)>            \\"
    puts "  -sel1, -sel2 .. <VMD selection of solvent species 1, 2, ...>            \\"
    puts "  -mode1, -mode2  <molecule definition of selX (whole, residue,           \\"
    puts "                   segment or atom)> (default: residue)                   \\"
    puts "  -insertion      <random, fixed_orientation, fixed or binding>           \\"
    puts "                   (default: random)                                      \\"
    puts "  -maxins         <number of insertions per frame> (default: 1000)        \\"
    puts "  -seed           <random seed> (default: 1)                              \\"
    puts "  -temperature    <temperature (K)> (default: 298.0)                      \\"
    puts "  -ensemble       <nvt or npt> (default: nvt)                             \\"
    puts "  -ndiv           <number of divisions (engdiv)> (default: 1)             \\"
    puts "  -division       <frame or trajectory> (default: frame)                  \\"
    puts "  -self_weight    <weight by self energy (true or false)> (default: true) \\"
    puts "  -correlation    <correlation matrix corref (true or false)> (default: true)\\"
    puts "  -max_trial      <max. trials per insertion (binding)> (default: 10000)  \\"
    puts "  -stop_failed_insertion <stop when max_trial is reached (true or false)> \\"
    puts "                   (default: true)                                        \\"
    puts "  energy and energy coordinate options: same as ersoln                    \\"
    puts "  binding mode (insertion = binding):                                     \\"
    puts "  -fsdf           <dx file of the SDF of the guest in the host frame>     \\"
    puts "  -fhost_ref      <xyz file of the host atoms for fitting (SDF frame)>    \\"
    puts "  -sel_host_fit   <VMD selection of the host atoms for fitting>           \\"
    puts "  -sel_guest_center <VMD selection of the guest atoms placed on the SDF   \\"
    puts "                   point> (default: whole solute)                         \\"
    puts "  -sdf_threshold  <SDF threshold of the binding region> (default: 1.0e-5) \\"
    puts "  -calc_standard_correction <true: only the volume of the bound state V_B \\"
    puts "                   for the standard-state correction, without the         \\"
    puts "                   solute-solvent energies (true or false)>               \\"
    puts "                   (default: false)                                       \\"
    puts "  -bound_energy   <none, vdw, vdw_attractive, vdw_repulsive or elec>      \\"
    puts "  -sel_guest_energy, -sel_host_energy <VMD selections for bound_energy>   \\"
    puts "  -bound_energy_min, -bound_energy_max <energy window (kcal/mol)>         \\"
    puts "  -bound_energy_cutoff <cutoff of bound_energy (A)> (default: 12.0)       \\"
    puts "  -sel_guest_distance, -sel_host_distance <VMD selections; the distance   \\"
    puts "                   between their centers of mass is used for the bound    \\"
    puts "                   state when both are given>                             \\"
    puts "  -bound_distance_min, -bound_distance_max <distance window (A)>          \\"
    puts "  -prep_only      <only input files are prepared (true or false)>"
    puts ""
    puts "Example (binding of aspirin to b-cyclodextrin):"
    puts "anatra erref                                               \\"
    puts "  -stype            parm7                                  \\"
    puts "  -sfile            hg_in_water.prmtop                     \\"
    puts "  -tintype          dcd                                    \\"
    puts "  -tin              host_in_water.dcd                      \\"
    puts "  -tin_solute       guest_in_gas.dcd                       \\"
    puts "  -fhead            refs                                   \\"
    puts "  -sel0             resname APR                            \\"
    puts "  -sel1             resname BCD                            \\"
    puts "  -sel2             resname WAT                            \\"
    puts "  -mode1            whole                                  \\"
    puts "  -insertion        binding                                \\"
    puts "  -fsdf             sdf.dx                                 \\"
    puts "  -fhost_ref        refbcd.xyz                             \\"
    puts "  -sel_host_fit     resname BCD and name O15 O16 O17 O18 O19 O20 O21 \\"
    puts "  -sel_guest_center resname APR and noh                    \\"
    puts "  -bound_energy     vdw_attractive                         \\"
    puts "  -sel_guest_energy resname APR                            \\"
    puts "  -sel_host_energy  resname BCD                            \\"
    puts "  -bound_energy_min -38.8630197                            \\"
    puts "  -bound_energy_max -9.3507904                             \\"
    puts "  -bound_energy_cutoff 9.0                                 \\"
    puts "  -stop_failed_insertion false                             \\"
    puts "  -rvdwcut 9.0 -relcut 9.0 -pme_alpha 0.30768 -pme_grids 64 48 48 \\"
    puts "  -ecdmin -60.0"
    puts ""
    puts "For the standard-state correction, add -calc_standard_correction true (and e.g."
    puts "-maxins 5000) to the above: bound_volume.tt gives V_B and dG_corr."
    puts ""
    exit
  }

}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc define_optinfo {} {
#-------------------------------------------------------------------------------

  global opt

  set opt(fhead)                 "refs"
  set opt(dt)                    1.0
  set opt(sfile_refs)            ""
  set opt(tin_solute)            ""
  set opt(temperature)           298.0
  set opt(ensemble)              "nvt"
  set opt(ndiv)                  1
  set opt(division)              "frame"
  set opt(self_weight)           true
  set opt(correlation)           true
  set opt(insertion)             "random"
  set opt(maxins)                1000
  set opt(seed)                  1
  set opt(max_trial)             10000
  set opt(stop_failed_insertion) true
  set opt(calc_standard_correction) false
  set opt(output_dir)            "./"

  # binding mode
  set opt(fsdf)                  ""
  set opt(fhost_ref)             ""
  set opt(sel_host_fit)          ""
  set opt(sel_guest_center)      ""
  set opt(sel_guest_energy)      ""
  set opt(sel_host_energy)       ""
  set opt(sdf_threshold)         1.0e-5
  set opt(bound_energy)          "none"
  set opt(bound_energy_min)      -1.0e30
  set opt(bound_energy_max)       1.0e30
  set opt(bound_energy_cutoff)   12.0
  set opt(sel_guest_distance)    ""
  set opt(sel_host_distance)     ""
  set opt(bound_distance_min)    0.0
  set opt(bound_distance_max)    1.0e30
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc opt_keys {} {
#-------------------------------------------------------------------------------
  return [list fhead dt sfile_refs tin_solute temperature ensemble ndiv \
               division self_weight correlation insertion maxins seed       \
               max_trial stop_failed_insertion calc_standard_correction     \
               fsdf fhost_ref                                               \
               sel_host_fit                                                 \
               sel_guest_center sel_guest_energy sel_host_energy            \
               sdf_threshold bound_energy bound_energy_min bound_energy_max \
               bound_energy_cutoff sel_guest_distance sel_host_distance     \
               bound_distance_min bound_distance_max output_dir]
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc read_optinfo {arglist} {
#-------------------------------------------------------------------------------

  global opt
  global seltxt

  foreach key [opt_keys] {
    set opt($key) [parse_arguments $arglist "-$key" "value" $opt($key)]
  }

  for {set isel 0} {$isel < $seltxt(nsel)} {incr isel} {
    if {$isel == 0} {
      set opt(mode$isel) "whole"
    } else {
      set opt(mode$isel) "residue"
    }
    set opt(mode$isel) [parse_arguments $arglist "-mode$isel" "value" \
                          $opt(mode$isel)]
  }
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc show_optinfo {} {
#-------------------------------------------------------------------------------

  global opt
  global seltxt

  puts "<< option info >>"
  foreach key [opt_keys] {
    puts [format "%-22s = %s" $key $opt($key)]
  }
  for {set isel 0} {$isel < $seltxt(nsel)} {incr isel} {
    puts [format "%-22s = %s" "mode$isel" $opt(mode$isel)]
  }
  puts ""
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc refs_traj_index {sel solute_index mol_refs seltext} {
#-------------------------------------------------------------------------------
# atom indices (1-based) of sel in the reference trajectory
#   mol_refs <  0 : reference system = solution system minus solute
#   mol_refs >= 0 : the same selection applied to the reference structure
#-------------------------------------------------------------------------------

  set ind [$sel get index]

  if {$mol_refs >= 0} {
    set sel_refs [atomselect $mol_refs "$seltext"]
    set ind_refs [$sel_refs get index]
    if {[llength $ind_refs] != [llength $ind]} {
      puts "Error: number of atoms of \"$seltext\" differs between sfile and sfile_refs."
      exit
    }
    set traj_index {}
    foreach i $ind_refs {
      lappend traj_index [expr $i + 1]
    }
    return $traj_index
  }

  set traj_index {}
  foreach i $ind {
    if {[lsearch -exact -integer $solute_index $i] >= 0} {
      puts "Error: solvent selection \"$seltext\" contains solute atoms."
      exit
    }
    set nbefore 0
    foreach j $solute_index {
      if {$j < $i} {
        incr nbefore
      }
    }
    lappend traj_index [expr $i + 1 - $nbefore]
  }
  return $traj_index
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc solute_traj_index {sel solute_index seltext} {
#-------------------------------------------------------------------------------
# atom indices (1-based) of sel in the solute trajectory
#-------------------------------------------------------------------------------

  set traj_index {}
  foreach i [$sel get index] {
    set k [lsearch -exact -integer $solute_index $i]
    if {$k < 0} {
      puts "Error: selection \"$seltext\" contains atoms not in the solute."
      exit
    }
    lappend traj_index [expr $k + 1]
  }
  return $traj_index
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc analyze {} {
#-------------------------------------------------------------------------------

  global str
  global traj
  global seltxt
  global opt
  global ene
  global hist
  global common

  set anatra_path $::env(ANATRA_PATH);list
  set fort        "${anatra_path}/f90/bin/erref.x";list

  # check parameters
  #
  if {$str(stype) != "parm7"} {
    puts "Error: only parm7 (AMBER prmtop) is supported as structure file."
    exit
  }
  if {$seltxt(nsel) < 2} {
    puts "Error: -sel0 (solute) and at least -sel1 (solvent) are necessary."
    exit
  }
  if {$traj(tin) == "" && $traj(flist_traj) == ""} {
    puts "Error: -tin or -flist_traj should be specified."
    exit
  }
  if {$opt(tin_solute) == ""} {
    puts "Error: -tin_solute should be specified."
    exit
  }
  set is_binding [expr {[string tolower $opt(insertion)] == "binding"}]
  if {!$is_binding && [string is true $opt(calc_standard_correction)]} {
    puts "Error: -calc_standard_correction true is available only with -insertion binding."
    exit
  }
  if {$is_binding} {
    if {$opt(fsdf) == "" || $opt(fhost_ref) == "" || $opt(sel_host_fit) == ""} {
      puts "Error: -fsdf, -fhost_ref and -sel_host_fit are necessary for binding."
      exit
    }
    if {[string tolower $opt(bound_energy)] != "none" && \
        ($opt(sel_guest_energy) == "" || $opt(sel_host_energy) == "")} {
      puts "Error: -sel_guest_energy and -sel_host_energy are necessary for bound_energy."
      exit
    }
  }

  # load structures
  #
  puts ""
  puts "--------------------"
  puts " Setup selection"
  puts "--------------------"
  puts ""

  set mol [mol load $str(stype) "$str(sfile)"]
  set mol_refs -1
  if {$opt(sfile_refs) != ""} {
    set ext [string tolower [file extension $opt(sfile_refs)]]
    if {$ext == ".psf"} {
      set mol_refs [mol load psf "$opt(sfile_refs)"]
    } else {
      set mol_refs [mol load parm7 "$opt(sfile_refs)"]
    }
  }

  # solute
  #
  set nsel $seltxt(nsel)
  set sel(0)        [atomselect $mol "$seltxt(0)"]
  set solute_index  [$sel(0) get index]
  set fmolinfo(0)   [format "%s.er.0.molinfo" $opt(fhead)]
  puts [format "selection %5d : %s (solute)" 0 $seltxt(0)]
  write_er_molinfo $sel(0) $fmolinfo(0) \
    [solute_traj_index $sel(0) $solute_index $seltxt(0)]

  # solvent species
  #
  for {set isel 1} {$isel < $nsel} {incr isel} {
    puts [format "selection %5d : %s" $isel $seltxt($isel)]
    set sel($isel)      [atomselect $mol "$seltxt($isel)"]
    set fmolinfo($isel) [format "%s.er.%i.molinfo" $opt(fhead) $isel]
    write_er_molinfo $sel($isel) $fmolinfo($isel) \
      [refs_traj_index $sel($isel) $solute_index $mol_refs $seltxt($isel)]
  }

  # binding mode
  #
  if {$is_binding} {
    set fbind(host_fit) [format "%s.er.host_fit.molinfo" $opt(fhead)]
    set s [atomselect $mol "$opt(sel_host_fit)"]
    write_er_molinfo $s $fbind(host_fit) \
      [refs_traj_index $s $solute_index $mol_refs $opt(sel_host_fit)]

    set fbind(guest_center) ""
    if {$opt(sel_guest_center) != ""} {
      set fbind(guest_center) [format "%s.er.guest_center.molinfo" $opt(fhead)]
      set s [atomselect $mol "$opt(sel_guest_center)"]
      write_er_molinfo $s $fbind(guest_center) \
        [solute_traj_index $s $solute_index $opt(sel_guest_center)]
    }

    set fbind(guest_energy) ""
    set fbind(host_energy)  ""
    if {[string tolower $opt(bound_energy)] != "none"} {
      set fbind(guest_energy) [format "%s.er.guest_energy.molinfo" $opt(fhead)]
      set s [atomselect $mol "$opt(sel_guest_energy)"]
      write_er_molinfo $s $fbind(guest_energy) \
        [solute_traj_index $s $solute_index $opt(sel_guest_energy)]

      set fbind(host_energy) [format "%s.er.host_energy.molinfo" $opt(fhead)]
      set s [atomselect $mol "$opt(sel_host_energy)"]
      write_er_molinfo $s $fbind(host_energy) \
        [refs_traj_index $s $solute_index $mol_refs $opt(sel_host_energy)]
    }

    set fbind(guest_distance) ""
    set fbind(host_distance)  ""
    if {($opt(sel_guest_distance) == "") != ($opt(sel_host_distance) == "")} {
      puts "Error: both -sel_guest_distance and -sel_host_distance are necessary."
      exit
    }
    if {$opt(sel_guest_distance) != ""} {
      set fbind(guest_distance) [format "%s.er.guest_distance.molinfo" $opt(fhead)]
      set s [atomselect $mol "$opt(sel_guest_distance)"]
      write_er_molinfo $s $fbind(guest_distance) \
        [solute_traj_index $s $solute_index $opt(sel_guest_distance)]

      set fbind(host_distance) [format "%s.er.host_distance.molinfo" $opt(fhead)]
      set s [atomselect $mol "$opt(sel_host_distance)"]
      write_er_molinfo $s $fbind(host_distance) \
        [refs_traj_index $s $solute_index $mol_refs $opt(sel_host_distance)]
    }
  }

  # control file for the fortran program
  #
  set finp [format "%s.erref.inp" $opt(fhead)]
  set fout [format "%s.erref.out" $opt(fhead)]

  set f [open $finp "w"]
  puts $f " &input_param"
  write_er_input_traj $f $traj(flist_traj) $traj(tin)
  puts $f "   fprmtop    = \"$str(sfile)\""
  puts $f " /"

  puts $f " &trajopt_param"
  puts $f "   dt      = $opt(dt)"
  puts -nonewline $f "   molinfo ="
  for {set isel 0} {$isel < $nsel} {incr isel} {
    puts -nonewline $f " \"$fmolinfo($isel)\""
  }
  puts $f ""
  puts $f " /"

  write_er_energyinfo $f
  write_er_histinfo   $f

  puts $f " &option_param"
  puts $f "   temperature           = $opt(temperature)"
  puts $f "   ensemble              = \"$opt(ensemble)\""
  puts $f "   ndiv                  = $opt(ndiv)"
  puts $f "   division              = \"$opt(division)\""
  puts $f "   self_weight           = .$opt(self_weight)."
  puts $f "   correlation           = .$opt(correlation)."
  puts $f "   insertion             = \"$opt(insertion)\""
  puts $f "   maxins                = $opt(maxins)"
  puts $f "   seed                  = $opt(seed)"
  puts $f "   max_trial             = $opt(max_trial)"
  puts $f "   stop_failed_insertion = .$opt(stop_failed_insertion)."
  puts $f "   calc_standard_correction = .$opt(calc_standard_correction)."
  puts $f "   ftraj_solute          = \"$opt(tin_solute)\""
  puts $f "   output_dir            = \"$opt(output_dir)\""
  puts -nonewline $f "   mode                  ="
  for {set isel 0} {$isel < $nsel} {incr isel} {
    puts -nonewline $f " \"$opt(mode$isel)\""
  }
  puts $f ""
  puts $f " /"

  if {$is_binding} {
    puts $f " &binding_param"
    puts $f "   fsdf                 = \"$opt(fsdf)\""
    puts $f "   fhost_ref            = \"$opt(fhost_ref)\""
    puts $f "   molinfo_host_fit     = \"$fbind(host_fit)\""
    puts $f "   molinfo_guest_center = \"$fbind(guest_center)\""
    puts $f "   molinfo_guest_energy = \"$fbind(guest_energy)\""
    puts $f "   molinfo_host_energy  = \"$fbind(host_energy)\""
    puts $f "   sdf_threshold        = $opt(sdf_threshold)"
    puts $f "   bound_energy         = \"$opt(bound_energy)\""
    puts $f "   bound_energy_min     = $opt(bound_energy_min)"
    puts $f "   bound_energy_max     = $opt(bound_energy_max)"
    puts $f "   bound_energy_cutoff  = $opt(bound_energy_cutoff)"
    puts $f "   molinfo_guest_distance = \"$fbind(guest_distance)\""
    puts $f "   molinfo_host_distance  = \"$fbind(host_distance)\""
    puts $f "   bound_distance_min   = $opt(bound_distance_min)"
    puts $f "   bound_distance_max   = $opt(bound_distance_max)"
    puts $f " /"
  }
  close $f

  run_er_fortran $fort $finp $fout $common(prep_only)

  exit
}
#-------------------------------------------------------------------------------
