#-------------------------------------------------------------------------------
#
#  Procedures shared by ersoln and erref
#    - interaction parameters  (&energy_param)
#    - energy coordinate       (&hist_param)
#    - molinfo output of VMD selections
#
#  (c) Copyright 2026 Osaka Univ. All rights reserved.
#
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc define_er_energyinfo {} {
#-------------------------------------------------------------------------------

  global ene

  set ene(elec_type)        "pme"
  set ene(vdw_switch)       "potential_charmm"
  set ene(pbc)              true
  set ene(rvdw_switch)      ""
  set ene(rvdwcut)          12.0
  set ene(relcut)           12.0
  set ene(pme_alpha)        0.0
  set ene(pme_tolerance)    1.0e-5
  set ene(pme_grids)        "64 64 64"
  set ene(pme_spline_order) 4
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc read_er_energyinfo {arglist} {
#-------------------------------------------------------------------------------

  global ene

  foreach key [list elec_type vdw_switch pbc rvdw_switch rvdwcut relcut \
                    pme_alpha pme_tolerance pme_grids pme_spline_order] {
    set ene($key) [parse_arguments $arglist "-$key" "value" $ene($key)]
  }

  # default: no switching
  if {$ene(rvdw_switch) == ""} {
    set ene(rvdw_switch) $ene(rvdwcut)
  }
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc show_er_energyinfo {} {
#-------------------------------------------------------------------------------

  global ene

  puts "<< energy info >>"
  foreach key [list elec_type vdw_switch pbc rvdw_switch rvdwcut relcut \
                    pme_alpha pme_tolerance pme_grids pme_spline_order] {
    puts [format "%-16s = %s" $key $ene($key)]
  }
  puts ""
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc write_er_energyinfo {f} {
#-------------------------------------------------------------------------------

  global ene

  puts $f " &energy_param"
  puts $f "   elec_type        = \"$ene(elec_type)\""
  puts $f "   vdw_switch       = \"$ene(vdw_switch)\""
  puts $f "   pbc              = .$ene(pbc)."
  puts $f "   rvdw_switch      = $ene(rvdw_switch)"
  puts $f "   rvdwcut          = $ene(rvdwcut)"
  puts $f "   relcut           = $ene(relcut)"
  puts $f "   pme_alpha        = $ene(pme_alpha)"
  puts $f "   pme_tolerance    = $ene(pme_tolerance)"
  puts $f "   pme_grids        = $ene(pme_grids)"
  puts $f "   pme_spline_order = $ene(pme_spline_order)"
  puts $f " /"
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc define_er_histinfo {} {
#-------------------------------------------------------------------------------
# parameter names are the same as &hist in ERmod
#-------------------------------------------------------------------------------

  global hist

  set hist(ecdmin) -20.0
  set hist(ecfmns) -0.20
  set hist(ecdcen)  0.0
  set hist(eccore) 20.0
  set hist(ecdmax)  1.0e11
  set hist(eclbin)  5.0e-2
  set hist(ecfbin)  2.0e-3
  set hist(ec0bin)  2.0e-4
  set hist(finfac) 10.0
  set hist(pecore) 200
  # parameters of each species in a file of the EcdInfo format (optional)
  set hist(fecdinfo) ""
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc read_er_histinfo {arglist} {
#-------------------------------------------------------------------------------

  global hist

  foreach key [list ecdmin ecfmns ecdcen eccore ecdmax \
                    eclbin ecfbin ec0bin finfac pecore fecdinfo] {
    set hist($key) [parse_arguments $arglist "-$key" "value" $hist($key)]
  }
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc show_er_histinfo {} {
#-------------------------------------------------------------------------------

  global hist

  puts "<< energy coordinate info >>"
  foreach key [list ecdmin ecfmns ecdcen eccore ecdmax \
                    eclbin ecfbin ec0bin finfac pecore fecdinfo] {
    puts [format "%-16s = %s" $key $hist($key)]
  }
  puts ""
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc write_er_histinfo {f} {
#-------------------------------------------------------------------------------

  global hist

  puts $f " &hist_param"
  foreach key [list ecdmin ecfmns ecdcen eccore ecdmax \
                    eclbin ecfbin ec0bin finfac pecore] {
    puts $f [format "   %-6s = %s" $key $hist($key)]
  }
  if {$hist(fecdinfo) != ""} {
    puts $f [format "   %-6s = \"%s\"" fecdinfo $hist(fecdinfo)]
  }
  puts $f " /"
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc write_er_molinfo {sel fname {traj_index ""}} {
#-------------------------------------------------------------------------------
# molinfo for the ER programs:
#   resid resname name mass charge traj_index segname prmtop_index
#   traj_index   : atom index (1-based) in the trajectory to be analyzed
#                  (default: the same as prmtop_index)
#   prmtop_index : atom index (1-based) in the prmtop (sfile)
#-------------------------------------------------------------------------------

  set rnam [$sel get resname]
  set res  [$sel get resid]
  set mass [$sel get mass]
  set anam [$sel get name]
  set chg  [$sel get charge]
  set ind  [$sel get index]
  set segn [$sel get segname]
  set natm [llength $res]

  if {$natm == 0} {
    puts "Error: selection for $fname is empty."
    exit
  }

  if {$traj_index == ""} {
    foreach i $ind {
      lappend traj_index [expr $i + 1]
    }
  }

  set f [open $fname "w"]
  for {set iatm 0} {$iatm < $natm} {incr iatm} {
    set seg [lindex $segn $iatm]
    if {$seg == ""} {
      set seg "SYS"
    }
    puts $f [format "%10d  %6s  %6s  %15.7f  %15.7f  %d  %6s  %d" \
      [lindex $res  $iatm]           \
      [lindex $rnam $iatm]           \
      [lindex $anam $iatm]           \
      [lindex $mass $iatm]           \
      [lindex $chg  $iatm]           \
      [lindex $traj_index $iatm]     \
      $seg                           \
      [expr [lindex $ind $iatm] + 1]]
  }
  close $f
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc write_er_input_traj {f flist_traj tin} {
#-------------------------------------------------------------------------------

  set ntraj [llength $tin]

  if {$flist_traj != ""} {
    puts $f "   flist_traj = \"$flist_traj\""
  }
  if {$ntraj > 0} {
    puts -nonewline $f "   ftraj      ="
    for {set i 0} {$i < $ntraj} {incr i} {
      puts -nonewline $f " \"[lindex $tin $i]\""
    }
    puts $f ""
  }
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
proc run_er_fortran {fort finp fout prep_only} {
#-------------------------------------------------------------------------------

  if {!$prep_only} {
    puts "Calculation is performed with ANATRA fortran program:"
    puts "$fort ..."
    puts "=== INPUT ==="
    puts [exec cat $finp]
    puts "============="
    if {[catch {exec $fort $finp >& $fout} msg]} {
      puts "Error in $fort (see $fout)"
    }
    puts ""
    puts "=== OUTPUT ==="
    puts [exec cat $fout]
  }

  puts "=============="
  puts ">> Finished"
}
#-------------------------------------------------------------------------------
