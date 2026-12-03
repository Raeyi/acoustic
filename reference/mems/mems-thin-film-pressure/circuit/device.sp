* PMUT field-fit pressure receiver, exp(+jwt). p-pr in V represents front pressure in Pa per model.json.
* Current at ep enters device. ep-en in V. Pressure input is a one-way probe.
.subckt mems_sensor ep en p pr
Cstatic ep cbase 5.6797556192814339e-11
Estat cbase en p pr -1.3837220373905033e-06
Rloss ep en 21614342.92705686
Rm ep m1 118759.6290312793
Lm m1 m2 32.318604349071855
Cm m2 fbase 2.1052126311015454e-13
Eforce fbase en p pr 0.03645711773359301
.ends mems_sensor
