# ===========================================================================
# RIVASand — reproduction of the static-bias initialisation "pin"
#
# Self-contained. One RIVASand element, undrained cyclic direct simple shear
# with a static shear bias, run under two loading orders that differ ONLY in
# when the bias is installed relative to updateMaterialStage -> 1:
#
#   BIAS_ORDER = pre    static bias installed while the material is still
#                       elastic (stage 0), then plasticity is switched on.
#                       This is what a sloping-ground BVP does: gravity
#                       produces the slope shear, then the materials are
#                       activated.
#
#   BIAS_ORDER = post   K0 consolidation only in stage 0, plasticity switched
#                       on, and the bias applied afterwards with plasticity
#                       live. This is what the laboratory does (LEAP-2022:
#                       "a static shear stress was applied after consolidation
#                       and before cyclic shearing").
#
# Both orders reach the SAME stress state before cycling. The cyclic response
# is nevertheless completely different — see README.md.
#
# usage:
#   OpenSees.exe pin_repro.tcl <sigma_v0> <Dr> <CSR> <alpha> <Ncyc> <order> <tag>
#   e.g.  OpenSees.exe pin_repro.tcl 40 0.663 0.27 0.375 80 pre  PIN_pre
#         OpenSees.exe pin_repro.tcl 40 0.663 0.27 0.375 80 post PIN_post
#
# writes results/<tag>.csv        t, sigv, tau, gamma, ru, cyc
#        results/<tag>_state.txt  stress / strain / full state vector at the
#                                 moment cyclic shearing starts
# ===========================================================================
wipe
model BasicBuilder -ndm 3 -ndf 4

set sigma_v0 [expr {[llength $argv] >= 1 ? double([lindex $argv 0]) : 40.0}]
set Dr       [expr {[llength $argv] >= 2 ? double([lindex $argv 1]) : 0.663}]
set CSR      [expr {[llength $argv] >= 3 ? double([lindex $argv 2]) : 0.27}]
set alpha    [expr {[llength $argv] >= 4 ? double([lindex $argv 3]) : 0.375}]
set Ncyc     [expr {[llength $argv] >= 5 ? int([lindex $argv 4]) : 80}]
set ORDER    [expr {[llength $argv] >= 6 ? [lindex $argv 5] : "post"}]
set tag      [expr {[llength $argv] >= 7 ? [lindex $argv 6] : "pin_repro"}]

# project void-ratio convention for Ottawa F-65: emax 0.78, emin 0.51
set e0     [expr {0.78 - $Dr*(0.78-0.51)}]
set tau_in [expr {$alpha*$sigma_v0}]
set tau_cy [expr {$CSR*$sigma_v0}]
set period 1.0
set deltaT 0.005
set pi 3.14159265358979

puts "RIVASand pin repro: sigv=$sigma_v0 Dr=$Dr e0=[format %.4f $e0] \
CSR=$CSR alpha=$alpha order=$ORDER Ncyc=$Ncyc tag=$tag"

# ---- material: the frozen Ottawa F-65 row, production `geo` options --------
nDMaterial RIVASand 1 $Dr 1.25 1.125 122.44207260468994 0.945 0.025 \
    0.78 0.51 10.0 1.5 0.65 \
    -nSub 8 -stressScale 1.0 -tangentPMin 2.0 -stage 0 \
    -reversalLatch -pResidual 1.013 -geostaticAdmission

# ---- one u-p brick --------------------------------------------------------
node 1 0 0 0; node 2 1 0 0; node 3 1 1 0; node 4 0 1 0
node 5 0 0 1; node 6 1 0 1; node 7 1 1 1; node 8 0 1 1

# Staged permeability. Consolidation and the bias step must be DRAINED;
# pinning the top pore pressure is not enough on a 1 m element, because at the
# undrained value the degree of consolidation over the hold is only a few
# percent. Build with a high k, drop it before cycling.
set kDrain 1.0e-3
set kUndr  1.0e-9
element brickUP 1  1 2 3 4 5 6 7 8  1  2.0e6 1.0 $kDrain $kDrain $kDrain

# base fully fixed (pp free); top: uy fixed, pp pinned to zero for drainage;
# ux and uz tied across the top so the specimen shears as a block
fix 1 1 1 1 0; fix 2 1 1 1 0; fix 3 1 1 1 0; fix 4 1 1 1 0
fix 5 0 1 0 1; fix 6 0 1 0 1; fix 7 0 1 0 1; fix 8 0 1 0 1
equalDOF 5 6 1 3; equalDOF 5 7 1 3; equalDOF 5 8 1 3

# light Rayleigh, quasi-static transient
set rd 0.001
set w1 [expr {2.0*$pi/$period}]
set w2 [expr {2.0*$pi/($period/2.0)}]
set Kp [expr {2.0*$w1*$w2/($w1*$w1-$w2*$w2)*(-$rd/$w1+$rd/$w2)}]
set Mp [expr {2.0*$w1*$w2/($w1*$w1-$w2*$w2)*($rd*$w1-$rd*$w2)}]
set gam 1.5
set bet [expr {pow($gam+0.5,2)/4.0}]

proc dumpState {fname} {
    set fh [open $fname w]
    puts $fh "stress: [eleResponse 1 material 1 stress]"
    puts $fh "strain: [eleResponse 1 material 1 strain]"
    puts $fh "state: [eleResponse 1 material 1 state]"
    close $fh
}

# ---- stage 0: elastic. Vertical always; bias too when ORDER = pre ----------
set Fv  [expr {-$sigma_v0/4.0}]
set Fh0 [expr {$ORDER eq "pre" ? $tau_in/4.0 : 0.0}]
pattern Plain 1 Constant {
    load 5 $Fh0 0 $Fv 0; load 6 $Fh0 0 $Fv 0
    load 7 $Fh0 0 $Fv 0; load 8 $Fh0 0 $Fv 0
}
constraints Transformation; numberer RCM; system BandGeneral
test NormDispIncr 1.0e-5 100 0; algorithm KrylovNewton
rayleigh $Mp 0.0 $Kp 0.0; integrator Newmark $gam $bet
analysis VariableTransient
for {set k 1} {$k <= 200} {incr k} { analyze 1 1000.0 }

# ---- activate plasticity --------------------------------------------------
updateMaterialStage -material 1 -stage 1
for {set k 1} {$k <= 100} {incr k} { analyze 1 100.0 }
for {set k 1} {$k <= 200} {incr k} { analyze 1 1000.0 }

# ---- ORDER = post: install the bias now, drained, plasticity live ----------
if {$ORDER eq "post" && $tau_in > 0.0} {
    set Fhb [expr {$tau_in/4.0}]
    set nb 40
    set vb {}
    for {set i 0} {$i <= $nb} {incr i} { lappend vb [expr {double($i)/$nb}] }
    # a Path series held at its last value; a Linear series would keep
    # growing with pseudo-time under the transient integrator
    timeSeries Path 2 -dt 0.5 -values $vb -useLast
    pattern Plain 2 2 {
        load 5 $Fhb 0 0 0; load 6 $Fhb 0 0 0
        load 7 $Fhb 0 0 0; load 8 $Fhb 0 0 0
    }
    for {set k 1} {$k <= $nb}  {incr k} { analyze 1 0.5 }
    for {set k 1} {$k <= 100} {incr k} { analyze 1 100.0 }
}

set s0 [eleResponse 1 material 1 stress]
set sigv0eff [expr {-[lindex $s0 2]}]
puts "before cycling: sigma_v' = [format %.3f $sigv0eff] kPa, \
tau = [format %.3f [lindex $s0 5]] kPa  (order=$ORDER)"

file mkdir results
dumpState "results/${tag}_state.txt"

# ---- undrained cyclic shear: only the cyclic component -------------------
loadConst -time 0.0
foreach d {xPerm yPerm zPerm} { setParameter -val $kUndr -eleRange 1 1 $d }
remove sp 5 4; remove sp 6 4; remove sp 7 4; remove sp 8 4
equalDOF 5 6 4; equalDOF 5 7 4; equalDOF 5 8 4

set Fhc [expr {$tau_cy/4.0}]
set Tend [expr {$Ncyc*$period}]
set npts [expr {int($Tend/$deltaT)+2}]
set vals {}
for {set i 0} {$i < $npts} {incr i} {
    lappend vals [expr {sin(2.0*$pi/$period*$i*$deltaT)}]
}
timeSeries Path 3 -dt $deltaT -values $vals
pattern Plain 3 3 {
    load 5 $Fhc 0 0 0; load 6 $Fhc 0 0 0
    load 7 $Fhc 0 0 0; load 8 $Fhc 0 0 0
}

set fp [open "results/${tag}.csv" w]
puts $fp "t,sigv,tau,gamma,ru,cyc"

wipeAnalysis
constraints Transformation; numberer RCM; system BandGeneral
test NormDispIncr 1.0e-5 60 0; algorithm KrylovNewton
rayleigh $Mp 0.0 $Kp 0.0; integrator Newmark $gam $bet
analysis VariableTransient

set t 0.0; set bf 0; set stop ""
while {$t < $Tend} {
    if {[analyze 1 $deltaT [expr {$deltaT/100.0}] $deltaT 20] != 0} {
        incr bf
        set t [expr {$t + $deltaT}]
        if {$bf > 80} { set stop "NOCONVERGE"; break }
        continue
    }
    set t [getTime]
    set s [eleResponse 1 material 1 stress]
    set sv [expr {-[lindex $s 2]}]
    set g  [nodeDisp 5 1]
    puts $fp [format "%.5f,%.6g,%.6g,%.6g,%.6g,%.5f" \
        $t $sv [lindex $s 5] $g [expr {1.0 - $sv/$sigv0eff}] [expr {$t/$period}]]
    if {abs($g) > 0.12} { set stop "GAMMA12"; break }
}
close $fp
if {$stop eq ""} { set stop "COMPLETE" }
puts "RESULT $stop $tag order=$ORDER sigv0eff=[format %.4g $sigv0eff] fails=$bf"
wipe
exit 0
