PMUT receive_loaded -- run ngspice -b -r receive_loaded.raw receive_loaded.sp
.include device.sp
Xpmut terminal 0 pressure 0 mems_sensor
Vpressure pressure 0 0 AC 1
Rread terminal 0 1000000
Cread terminal 0 9.9999999999999994e-12
.save v(terminal)
.ac lin 1 40000 40000
.ac lin 1 40400 40400
.ac lin 1 40800 40800
.ac lin 1 41200 41200
.ac lin 1 41600 41600
.ac lin 1 42000 42000
.ac lin 1 42400 42400
.ac lin 1 42800 42800
.ac lin 1 43200 43200
.ac lin 1 43600 43600
.ac lin 1 44000 44000
.ac lin 1 44400 44400
.ac lin 1 44800 44800
.ac lin 1 45200 45200
.ac lin 1 45600 45600
.ac lin 1 46000 46000
.ac lin 1 46400 46400
.ac lin 1 46800 46800
.ac lin 1 47200 47200
.ac lin 1 47600 47600
.ac lin 1 48000 48000
.ac lin 1 48400 48400
.ac lin 1 48800 48800
.ac lin 1 49200 49200
.ac lin 1 49600 49600
.ac lin 1 50000 50000
.ac lin 1 50400 50400
.ac lin 1 50800 50800
.ac lin 1 51200 51200
.ac lin 1 51600 51600
.ac lin 1 52000 52000
.end
