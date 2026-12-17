#!/usr/bin.gnuplot -p
e=0.143326345882E+03
set ar 1 from e/2,0 to e/2, graph 1 lt 10 dt '-' nohead
set key top left
set title "Energy distribution of final state - fast acoustic mode"
p [:700] 'LW/final_acoustic_T300_strt.out' w l t 'Energy spectrum of final states', \
            'LW/final_acoustic_T300_strt.out' u 1:3 w l t 'Scattering contribution', \
            'LW/final_acoustic_T300_strt.out' u 1:4 w l t 'Cohalescence contribution', \
             NaN lt 10 dt '-' t 'Half initial state energy'

