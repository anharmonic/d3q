#!/usr/bin.gnuplot -p
set ar 1 from 831./2,0 to 831./2, graph 1 lt 8 nohead
set title "Origin of extra peak at 831 cm^{-1} in optical band"
p [] 'LW/final_extrapk_T300_strt.out' w l t 'Energy spectrum of final states', \
     for [i=1:6] 'LW/final_extrapk_T300_strt.out' u 1:(column(i+2)) w l t 'To band '.i, \
             NaN lt 8 t 'Half initial state energy'

