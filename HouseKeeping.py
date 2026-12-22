from ByteReader import *

class HouseKeeping(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        
        self.__read()
        
    def __read(self):

        ByteReader._read_byte(self)
        self.gps_flag   = ByteReader._read_byte(self)
        
        if self.gps_flag == 1:

            self.pos_stat  = ByteReader._read_byte(self)
            self.time_stat = ByteReader._read_byte(self)

            if self.pos_stat == 1:

                self.longitude    = ByteReader._read_float(self)
                self.latitude     = ByteReader._read_float(self)
                self.gps_pos_time = ByteReader._read_int(self)

            if self.time_stat == 1:

                self.gps_sync_time = ByteReader._read_int(self)


        self.radar_time = ByteReader._read_int(self)
        print(self.radar_time)
        self.met_found  = ByteReader._read_byte(self)

        if self.met_found == 1:

            self.env_temp = ByteReader._read_float(self)
            self.pressure = ByteReader._read_float(self)
            self.rel_hum  = ByteReader._read_float(self)
            self.wind_sp  = ByteReader._read_float(self)
            self.wind_dir = ByteReader._read_float(self)

        self.scanner_found = ByteReader._read_byte(self)

        if self.scanner_found == 1:

            self.elev = ByteReader._read_float(self)
            self.azm  = ByteReader._read_float(self)

        self.rec_temp   = ByteReader._read_float(self)
        self.trans_temp = ByteReader._read_float(self)
        self.pc_temp    = ByteReader._read_float(self)
        self.rain_stat  = ByteReader._read_byte(self)

        self.heat_switch   = ByteReader._read_int(self)
        self.blow_switch   = ByteReader._read_int(self)
        self.rad_drive_cnt = ByteReader._read_int(self)

        self.free_mem = []
        self.tot_mem  = []

        for i in range(self.rad_drive_cnt):

            self.free_mem.append(ByteReader._read_int(self))
            self.tot_mem.append(ByteReader._read_int(self))

        self.inc_el    = ByteReader._read_float(self)
        self.inc_el_ax = ByteReader._read_float(self)
        self.meas_mode = ByteReader._read_byte(self)
        self.hirarchy  = ByteReader._read_byte(self)

        if self.hirarchy == 1:

            self.sl_model_no = ByteReader._read_int(self)

        self.sl_error     = ByteReader._read_byte(self)
        self.meas_run     = ByteReader._read_byte(self)
        self.hdd_overflow = ByteReader._read_byte(self)
        self.alarm_code   = ByteReader._read_byte(self)