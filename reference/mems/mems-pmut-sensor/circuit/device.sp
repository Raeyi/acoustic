* PMUT field-fit pressure receiver, exp(+jwt). p-pr in V represents front pressure in Pa per model.json.
* Current at ep enters device. ep-en in V. Pressure input is a one-way probe.
.subckt mems_sensor ep en p pr
Cstatic ep cbase 1.1372834088331048e-10
Estat cbase en p pr 9.6007706861742679e-06
Rloss ep en 14743081.45978724
Rm ep m1 42328.200230000213
Lm m1 m2 18.562367904329811
Cm m2 fbase 6.3095872941959253e-13
Eforce fbase en p pr 0.053823379036917862
.ends mems_sensor
