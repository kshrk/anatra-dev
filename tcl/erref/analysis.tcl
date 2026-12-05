#-------1---------2---------3---------4---------5---------6---------7---------8
#
#  Energy Representation : Reference Solvent System
#
#  (c) Copyright 2026 Osaka Univ. All rights reserved.
#
#-------1---------2---------3---------4---------5---------6---------7---------8


# Load ANATRA library
set     anatra_path $::env(ANATRA_PATH);list
set     libpath     "${anatra_path}/tcl/lib";list
lappend auto_path   $libpath;list
package require anatra 1.0;list


# Load sub-programs
set     fpath "${anatra_path}/tcl/erref";list
source  ${fpath}/../er_common/procedures.tcl;list
source  ${fpath}/procedures.tcl;list

print_title
show_usage $argv

puts ""
puts "\[Step 1\] Read Structure parameters"
puts ""
define_strinfo
read_strinfo $argv
show_strinfo

puts ""
puts "\[Step 2\] Read Trajectory parameters"
puts ""
define_trajinfo in
read_trajinfo   $argv in
show_trajinfo   in

puts ""
puts "\[Step 3\] Read Selection parameters"
puts ""
define_selinfo
read_selinfo $argv
show_selinfo

puts ""
puts "\[Step 4\] Read Option parameters"
puts ""
define_optinfo
define_er_energyinfo
define_er_histinfo
read_optinfo        $argv
read_er_energyinfo  $argv
read_er_histinfo    $argv
show_optinfo
show_er_energyinfo
show_er_histinfo

puts ""
puts "\[Step 5\] Read Common parameters"
puts ""
define_commoninfo
read_commoninfo $argv
show_commoninfo

puts ""
puts "\[Step 6\] Start Analysis"
puts ""
analyze

exit
