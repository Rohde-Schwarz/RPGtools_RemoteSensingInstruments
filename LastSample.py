import numpy as np

from ByteReader import *

class LastSample(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        
        self.__default_dr = 30   # [m]
        self.__defauls_dv = 0.04 # [m/s]
        
        self.__read_last_sample()

    def __check_connection(self):
        
        self.connection = ByteReader._read_byte(self)      
        
        if self.connection == 0:
            if self.__suppressout == False:
                print('The HOST is not connected to the radar')
            return False
        
        if self.connection != 1:
            if self.__suppressout == False:
                print('Invalid responce')
            return False
        
        if self.__suppressout == False:
            print('The HOST is connected to the radar')
        return True        
        
    def __check_running_measurements(self):
        
        self.meas_run = ByteReader._read_byte(self)      
        
        if self.meas_run == 0:
            if self.__suppressout == False:
                print('Measurements are not running')
            return False
        
        if self.meas_run != 1:
            if self.__suppressout == False:
                print('Invalid responce')
            return False
        
        if self.__suppressout == False:
            print('Measurements are running')
        return True
        
    def __read_last_sample(self):

        if self.__check_connection() == False:
            return
        
        if self.__check_running_measurements() == False:
            return
        
        self.samp_idx  = ByteReader._read_int(self)
        self.head_len  = ByteReader._read_int(self)
        self.cgprog    = ByteReader._read_int(self)
        self.model     = ByteReader._read_int(self) 
#         self.number    = ByteReader._read_int_big_endian(self)
        
        self.progname  = ByteReader._read_string(self)
        self.customer  = ByteReader._read_string(self)
        
        self.freq      = ByteReader._read_float(self)
        self.ant_sep   = ByteReader._read_float(self)
        self.ant_d     = ByteReader._read_float(self)
        self.ant_g     = ByteReader._read_float(self)
        self.hpbw      = ByteReader._read_float(self)
        self.radar_c   = ByteReader._read_float(self)
        self.pol_mode  = ByteReader._read_byte(self)
        self.comp_ena  = ByteReader._read_byte(self)
        self.antialia  = ByteReader._read_byte(self)
        self.samp_dur  = ByteReader._read_float(self)
        self.gps_lat   = ByteReader._read_float(self)
        self.gps_lon   = ByteReader._read_float(self)
        self.call_int  = ByteReader._read_int(self)
        self.raltn     = ByteReader._read_int(self)
        self.taltn     = ByteReader._read_int(self)
        self.haltn     = ByteReader._read_int(self)
        self.sequn     = ByteReader._read_int(self)
        self.ralts     = ByteReader._read_float_vector(self,self.raltn)
        self.talts     = ByteReader._read_float_vector(self,self.taltn)
        self.halts     = ByteReader._read_float_vector(self,self.haltn)
        self.nfft      = ByteReader._read_int_vector(self,self.sequn)
        self.rng_off   = ByteReader._read_int_vector(self,self.sequn)
        self.c_rep     = ByteReader._read_int_vector(self,self.sequn)
        self.seqint    = ByteReader._read_float_vector(self,self.sequn)
        self.dr        = ByteReader._read_float_vector(self,self.sequn)
        self.max_vel   = ByteReader._read_float_vector(self,self.sequn)
        self.center_f  = ByteReader._read_float_vector(self,self.sequn)
        self.cal_par   = ByteReader._read_int(self)
        self.samp_rate = ByteReader._read_int(self)
        self.max_range = ByteReader._read_int(self)
        
#         range_bin_num = math.ceil(self.max_range / self.__default_range_res)
#         vel_bin_num   = math.ceil(max(self.max_vel) / self.__defaulf_vel_res)
        
#         self.spectrum    = np.empty((vel_bin_num,range_bin_num))
#         self.spectrum[:] = np.nan
        
        self.sup_pow_lev  = ByteReader._read_byte(self)
        self.spk_filter   = ByteReader._read_byte(self)
        self.phase_corr   = ByteReader._read_byte(self)
        self.rel_pow_cor  = ByteReader._read_byte(self)
        self.fft_window   = ByteReader._read_byte(self)
        
        self.fft_input_range  = ByteReader._read_int(self)
        self.noise_filter     = ByteReader._read_float(self)
        self.chirp_table_prog = ByteReader._read_int(self)
        self.lim_meas         = ByteReader._read_byte(self)
        
        if self.lim_meas == 1:
            self.end_of_meas = ByteReader._read_int(self)
            self.scan_type   = ByteReader._read_byte(self)
            self.scan_mode   = ByteReader._read_byte(self)
            self.scan_dur    = ByteReader._read_int(self)
            self.base_fn     = ByteReader._read_string(self)
            
        self.arch_data   = ByteReader._read_byte(self)
        self.disk_full   = ByteReader._read_byte(self)
        self.sup_pow_lev = ByteReader._read_byte(self)
        self.meas_trig   = ByteReader._read_byte(self)
        self.meas_start  = ByteReader._read_int(self)
        self.meas_class  = ByteReader._read_byte(self)
        self.store_lv0   = ByteReader._read_byte(self)
        self.store_lv1    = ByteReader._read_byte(self)
        
        self.rep_idx     = ByteReader._read_int(self)
        self.mdf_idx     = ByteReader._read_int(self)
        self.rep_num     = ByteReader._read_int(self)
        self.mdf_num     = ByteReader._read_int(self)
        self.mbf_name    = ByteReader._read_string(self)
        
        self.mdf_list = []
        
        for i in range(self.mdf_num):
            self.mdf_list.append(ByteReader._read_string(self))
            
        # LV0 Data
        self.samp_t  = ByteReader._read_unsigned_int(self)
        self.samp_ms = ByteReader._read_int(self)
        self.qf      = ByteReader._read_byte(self)
        
        self.rr      = ByteReader._read_float(self)
        self.rel_hum = ByteReader._read_float(self)
        self.env_t   = ByteReader._read_float(self)
        self.baro_p  = ByteReader._read_float(self)
        self.ws      = ByteReader._read_float(self)
        self.wd      = ByteReader._read_float(self)
        self.dd_volt = ByteReader._read_float(self)
        self.dd_tb   = ByteReader._read_float(self)
        self.lwp     = ByteReader._read_float(self)
        self.pow_if  = ByteReader._read_float(self)
        self.elv     = ByteReader._read_float(self)
        self.azm     = ByteReader._read_float(self)
        self.status  = ByteReader._read_float(self)
        self.t_pow   = ByteReader._read_float(self)
        self.t_temp  = ByteReader._read_float(self)
        self.r_temp  = ByteReader._read_float(self)
        self.pc_temp = ByteReader._read_float(self)
        self.sky_tb  = ByteReader._read_float(self)
        self.inc_el  = ByteReader._read_float(self)
        self.inc_elax = ByteReader._read_float(self)
        
        self.t_prof   = ByteReader._read_float_vector(self,self.taltn)
        self.ah_prof  = ByteReader._read_float_vector(self,self.haltn)
        self.rh_prof  = ByteReader._read_float_vector(self,self.haltn)
        
        self.s_lev = ByteReader._read_float_vector(self,self.raltn)
        
        prof_msk = ByteReader._read_byte_vector(self,self.raltn)
        
        for msk in prof_msk:
            
            if msk == 0:
                continue
            
            block_n = ByteReader._read_byte(self)
            
            min_block_idx = ByteReader._read_short_int_vector(self,block_n)
            max_block_idx = ByteReader._read_short_int_vector(self,block_n)
            
            for i in range(block_n):
                
                block_width = max_block_idx[i] - min_block_idx[i] + 1
                
                Spec = ByteReader._read_float_vector(self,block_width)
            
            if self.antialia == 1:
                alias_msk = ByteReader._read_byte(self)
                min_vel   = ByteReader._read_float(self)
            
        # LV1 data
        
        self.ze = self.__init_nan_vector(self.raltn) 
        self.mv = self.__init_nan_vector(self.raltn)
        self.sw = self.__init_nan_vector(self.raltn)
        self.sk = self.__init_nan_vector(self.raltn)
        self.kt = self.__init_nan_vector(self.raltn)        
        self.ref_rat = self.__init_nan_vector(self.raltn)
        self.corr    = self.__init_nan_vector(self.raltn)
        self.phi     = self.__init_nan_vector(self.raltn)
        self.ze45    = self.__init_nan_vector(self.raltn)
        self.sldr    = self.__init_nan_vector(self.raltn)
        self.scorr   = self.__init_nan_vector(self.raltn)
        self.kdp     = self.__init_nan_vector(self.raltn)
        self.diff_at = self.__init_nan_vector(self.raltn)
             
        for i in range(self.raltn):
            
            if prof_msk[i] == 0:
                continue
                
            self.ze[i] = float(ByteReader._read_long_long(self)) / 10**7
            self.mv[i] = float(ByteReader._read_long_long(self)) / 10**7
            self.sw[i] = float(ByteReader._read_long_long(self)) / 10**7
            self.sk[i] = float(ByteReader._read_long_long(self)) / 10**7
            self.kt[i] = float(ByteReader._read_long_long(self)) / 10**7
            
            if self.pol_mode == 0:
                continue
                
            self.ref_rat[i] = float(ByteReader._read_long_long(self)) / 10**7
            self.corr[i]    = float(ByteReader._read_long_long(self)) / 10**7
            self.phi[i]     = float(ByteReader._read_long_long(self)) / 10**7
            
            if self.pol_mode != 2:
                continue
                
            self.ze45[i]    = float(ByteReader._read_long_long(self)) / 10**7
            self.sldr[i]    = float(ByteReader._read_long_long(self)) / 10**7
            self.scorr[i]   = float(ByteReader._read_long_long(self)) / 10**7
            self.kdp[i]     = float(ByteReader._read_long_long(self)) / 10**7
            self.diff_at[i] = float(ByteReader._read_long_long(self)) / 10**7
            
    def __init_nan_vector(self,n):
        
        v    = np.empty(n)
        v[:] = np.nan
        return v