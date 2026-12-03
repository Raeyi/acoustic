PMUT receive_loaded -- run ngspice -b -r receive_loaded.raw receive_loaded.sp
.include device.sp
Xpmut terminal 0 pressure 0 mems_sensor
Vpressure pressure 0 0 AC 0.5
Rread terminal 0 500000
Cread terminal 0 2.7e-11
.save v(terminal)
.ac lin 1 54000 54000
.ac lin 1 54400 54400
.ac lin 1 54800 54800
.ac lin 1 55200 55200
.ac lin 1 55600 55600
.ac lin 1 56000 56000
.ac lin 1 56400 56400
.ac lin 1 56800 56800
.ac lin 1 57200 57200
.ac lin 1 57600 57600
.ac lin 1 58000 58000
.ac lin 1 58400 58400
.ac lin 1 58800 58800
.ac lin 1 59200 59200
.ac lin 1 59600 59600
.ac lin 1 60000 60000
.ac lin 1 60400 60400
.ac lin 1 60800 60800
.ac lin 1 61200 61200
.ac lin 1 61600 61600
.ac lin 1 62000 62000
.ac lin 1 62400 62400
.ac lin 1 62800 62800
.ac lin 1 63200 63200
.ac lin 1 63600 63600
.ac lin 1 64000 64000
.ac lin 1 64400 64400
.ac lin 1 64800 64800
.ac lin 1 65200 65200
.ac lin 1 65600 65600
.ac lin 1 66000 66000
.ac lin 1 66400 66400
.ac lin 1 66800 66800
.ac lin 1 67200 67200
.ac lin 1 67600 67600
.ac lin 1 68000 68000
.ac lin 1 68400 68400
.ac lin 1 68800 68800
.ac lin 1 69200 69200
.ac lin 1 69600 69600
.ac lin 1 70000 70000
.end
