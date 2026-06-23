set terminal post eps enh color solid "Times" 20

pend_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/pendulum/"
out_string="euler_area.eps"
t=1
h(N)=t/N
set xlabel 'q'
set ylabel 'p'
set output out_string

p \
keyentry w p lt 1 pt 6 title 'starting (q,p)', \
keyentry w p lt 4 pt 4 title 'final (q,p)', \
"< head -1 euler_p0_q0" u 2:3 w p lw 3 lt 1 pt 6 notitle, \
"< head -1 euler_p1_q0" u 2:3 w p lw 3 lt 1 pt 6 notitle, \
"< head -1 euler_p0_q1" u 2:3 w p lw 3 lt 1 pt 6 notitle, \
"< head -1 euler_p1_q1" u 2:3 w p lw 3 lt 1 pt 6 notitle, \
"< tail -1 euler_p0_q0" u 2:3 w p lw 3 lt 4 pt 4 notitle, \
"< tail -1 euler_p1_q0" u 2:3 w p lw 3 lt 4 pt 4 notitle, \
"< tail -1 euler_p0_q1" u 2:3 w p lw 3 lt 4 pt 4 notitle, \
"< tail -1 euler_p1_q1" u 2:3 w p lw 3 lt 4 pt 4 notitle, \


