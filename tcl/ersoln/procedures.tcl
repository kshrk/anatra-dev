#-------------------------------------------------------------------------------
proc print_title {} {
#-------------------------------------------------------------------------------

  puts "============================================================"
  puts ""
  puts "        Energy Representation : Solution System"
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
    puts "anatra ersoln                                                             \\"
    puts "  -stype          <structure file type (parm7 only)>                     \\"
    puts "  -sfile          <structure file name (prmtop)>                         \\"
    puts "  -tintype        <input trajectory file type>                           \\"
    puts "  -tin            <input trajectory file name(s)>                        \\"
    puts "  -flist_traj     <trajectory file list (necessary if tin is not given)> \\"
    puts "  -fhead          <header of input/log/molinfo file names>               \\"
    puts "  -output_dir     <directory of the output files (engsln, aveuv.tt, ...) \\"
    puts "                   created if necessary> (default: ./)                   \\"
    puts "  -sel0           <VMD selection of the solute>                          \\"
    puts "  -sel1, -sel2 .. <VMD selection of solvent species 1, 2, ...>           \\"
    puts "  -mode0, -mode1  <molecule definition of selX (whole, residue,          \\"
    puts "                   segment or atom)> (default: mode0 whole, others residue)\\"
    puts "  -temperature    <temperature (K)> (default: 298.0)                     \\"
    puts "  -ensemble       <nvt or npt> (default: nvt)                            \\"
    puts "  -ndiv           <number of divisions (engdiv)> (default: 1)            \\"
    puts "  -division       <frame or trajectory> (default: frame)                 \\"
    puts "                   trajectory: one division per trajectory file          \\"
    puts "  -solute_species <species id of the solute if sel0 has plural          \\"
    puts "                   molecules> (default: 1)                               \\"
    puts "  -self_weight    <weight by self energy (true or false)> (default: false)\\"
    puts "  -calc_or_state  <distributions in the OR state for the ER-OR method:   \\"
    puts "                   engovl, avovl.tt and Prob_Result (true or false)>     \\"
    puts "                   (default: false)                                      \\"
    puts "  -refs_dist_prefix <prefix of the reference distributions engref.tt or \\"
    puts "                   engref.01, ...> (default: ../refs/engref)             \\"
    puts "  -elec_type      <pme or bare> (default: pme)                           \\"
    puts "  -vdw_switch     <potential_charmm, potential_gromacs,                  \\"
    puts "                   force_charmm or force_gromacs>                        \\"
    puts "  -pbc            <true or false> (default: true)                        \\"
    puts "  -rvdw_switch    <LJ switching distance (A)> (default: rvdwcut)         \\"
    puts "  -rvdwcut        <LJ cutoff distance (A)> (default: 12.0)               \\"
    puts "  -relcut         <real-space electrostatic cutoff (A)> (default: 12.0)  \\"
    puts "  -pme_alpha      <PME screening parameter (1/A)>                        \\"
    puts "                   (default: determined from pme_tolerance)              \\"
    puts "  -pme_tolerance  <tolerance of erfc(alpha*relcut)> (default: 1.0e-5)    \\"
    puts "  -pme_grids      <PME grids> (default: 64 64 64)                        \\"
    puts "  -pme_spline_order <B-spline order> (default: 4)                        \\"
    puts "  -ecdmin, -ecfmns, -ecdcen, -eccore, -ecdmax,                          \\"
    puts "  -eclbin, -ecfbin, -ec0bin, -finfac, -pecore                           \\"
    puts "                  <energy coordinate (same as &hist in ERmod)>           \\"
    puts "  -fecdinfo       <file of the energy-coordinate parameters of each      \\"
    puts "                   species, in the EcdInfo format of ERmod (optional)>   \\"
    puts "  -prep_only      <only input files are prepared (true or false)>"
    puts ""
    puts "Example:"
    puts "anatra ersoln                         \\"
    puts "  -stype       parm7                  \\"
    puts "  -sfile       hg_in_water.prmtop     \\"
    puts "  -tintype     dcd                    \\"
    puts "  -tin         run.dcd                \\"
    puts "  -fhead       soln                   \\"
    puts "  -sel0        resname APR            \\"
    puts "  -sel1        resname BCD            \\"
    puts "  -sel2        resname WAT            \\"
    puts "  -mode0       whole                  \\"
    puts "  -mode1       whole                  \\"
    puts "  -mode2       residue                \\"
    puts "  -temperature 298.0                  \\"
    puts "  -ensemble    npt                    \\"
    puts "  -rvdwcut     9.0                    \\"
    puts "  -relcut      9.0                    \\"
    puts "  -pme_alpha   0.30768                \\"
    puts "  -pme_grids   64 48 48               \\"
    puts "  -ecdmin      -60.0"
    puts ""
    exit
  }

}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc define_optinfo {} {
#-------------------------------------------------------------------------------

  global opt

  set opt(fhead)          "soln"
  set opt(dt)             1.0
  set opt(temperature)    298.0
  set opt(ensemble)       "nvt"
  set opt(ndiv)           1
  set opt(division)       "frame"
  set opt(solute_species) 1
  set opt(self_weight)    false
  set opt(calc_or_state)  false
  set opt(refs_dist_prefix) "../refs/engref"
  set opt(output_dir)     "./"
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc read_optinfo {arglist} {
#-------------------------------------------------------------------------------

  global opt
  global seltxt

  foreach key [list fhead dt temperature ensemble ndiv division \
                    solute_species self_weight calc_or_state refs_dist_prefix \
                    output_dir] {
    set opt($key) [parse_arguments $arglist "-$key" "value" $opt($key)]
  }

  # molecule definition of each selection
  #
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
  foreach key [list fhead dt temperature ensemble ndiv division \
                    solute_species self_weight calc_or_state refs_dist_prefix \
                    output_dir] {
    puts [format "%-16s = %s" $key $opt($key)]
  }
  for {set isel 0} {$isel < $seltxt(nsel)} {incr isel} {
    puts [format "%-16s = %s" "mode$isel" $opt(mode$isel)]
  }
  puts ""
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
  set fort        "${anatra_path}/f90/bin/ersoln.x";list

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

  # load structure and setup selections
  #
  puts ""
  puts "--------------------"
  puts " Setup selection"
  puts "--------------------"
  puts ""

  set mol [mol load $str(stype) "$str(sfile)"]

  set nsel $seltxt(nsel)
  for {set isel 0} {$isel < $nsel} {incr isel} {
    puts [format "selection %5d : %s" $isel $seltxt($isel)]
    set sel($isel) [atomselect $mol "$seltxt($isel)"]
    set fmolinfo($isel) [format "%s.er.%i.molinfo" $opt(fhead) $isel]
    write_er_molinfo $sel($isel) $fmolinfo($isel)
  }

  # control file for the fortran program
  #
  set finp [format "%s.ersoln.inp" $opt(fhead)]
  set fout [format "%s.ersoln.out" $opt(fhead)]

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
  puts $f "   temperature    = $opt(temperature)"
  puts $f "   ensemble       = \"$opt(ensemble)\""
  puts $f "   ndiv           = $opt(ndiv)"
  puts $f "   division       = \"$opt(division)\""
  puts $f "   solute_species = $opt(solute_species)"
  puts $f "   self_weight    = .$opt(self_weight)."
  puts $f "   calc_or_state  = .$opt(calc_or_state)."
  puts $f "   refs_dist_prefix = \"$opt(refs_dist_prefix)\""
  puts $f "   output_dir     = \"$opt(output_dir)\""
  puts -nonewline $f "   mode           ="
  for {set isel 0} {$isel < $nsel} {incr isel} {
    puts -nonewline $f " \"$opt(mode$isel)\""
  }
  puts $f ""
  puts $f " /"
  close $f

  run_er_fortran $fort $finp $fout $common(prep_only)

  exit
}
#-------------------------------------------------------------------------------
