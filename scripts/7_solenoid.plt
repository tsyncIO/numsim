set term post eps enh color solid "Times" 24
set out "solenoid.eps"

set object rectangle from 150,150 to 450,250
set contour base
unset surface
set view map
#set cntrparam cubicspline levels incremental -300,10,0
set cntrparam cubicspline levels incremental -10.,1,300
unset key
unset xtics
unset ytics

sp "Ar.dat" matrix with lines lt 1 lw 3
