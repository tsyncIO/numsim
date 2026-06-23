set term post eps enh color solid "Times" 24
set out "solenoid_zoom.eps"

set xrange [150:450]
set yrange [150:250]
set contour base
unset surface
set view map
#set cntrparam cubicspline levels incremental -300,10,0
set cntrparam cubicspline levels incremental -10.,1,300
unset key
unset xtics
unset ytics

sp "Ar.dat" matrix with lines lt 1 lw 3
