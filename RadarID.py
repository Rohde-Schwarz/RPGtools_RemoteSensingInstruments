from ByteReader import *

class RadarID(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        self.__read_radar_id()
        
    def __output(self):
        
        if self.__suppressout:
            return
        
        if self.connection == 0:
            print('The HOST is not connected to the radar')
            return
        
        if self.connection != 1:
            print('Invalid responce: ',self.connection)
            return
           
        print('Software version: {0:.2f}'.format(self.swversion))
        print('Subversion: {}'.format(self.sbversion))
        
        if self.model == 0:
            print('Radar model: RPG-FMCW-94-SP')
        if self.model == 1:
            print('Radar model: RPG-FMCW-94-DP')
        if self.model == 2:
            print('Radar model: RPG-FMCW-35-SP')
        if self.model == 3:
            print('Radar model: RPG-FMCW-35-DP')
            
        print('Fabrication year: {}'.format(self.year))
        print('Fabrication number: {}'.format(self.number))
        print('Customer: ' + self.customer)
        print('License: {}'.format(self.license))
        
        if self.scanner == 0:
            print('No positioner found')
        if self.scanner == 1:
            print('Positioner found')
            
        if self.polmode == 0:
            print('Single pol. radar')
        if self.polmode == 1:
            print('Dual pol. radar: LDR mode')
        if self.polmode == 2:
            print('Dual pol. radar: STSR mode')
            
        print('IF range min. frequency [Hz]: {0:.1f}'.format(self.IFmin))
        print('IF range max. frequency [Hz]: {0:.1f}'.format(self.IFmax))
        print('Wavelength [m]: {0:.4f}'.format(self.wavelen))
        print('Antenna diameter [m]: {0:.3f}'.format(self.ant_d))
        print('Antenna separation [m]: {0:.3f}'.format(self.ant_sep))
        print('Antenna gain [linear]: {0:.3f}'.format(self.ant_g))
        print('Half-power-beam-width [deg]: {0:.3f}'.format(self.hpbw))
        print('Subreflector blockage [%]: {0:.3f}'.format(self.ant_block))
        print('Receiver gain V-pol. [linear]: {0:.3f}'.format(self.vrec_g))
        print('Receiver gain H-pol. [linear]: {0:.3f}'.format(self.hrec_g))
        
        if self.fft_win == 0:
            print('FFT window: Rectangular')
        if self.fft_win == 1:
            print('FFT window: Parzen')
        if self.fft_win == 2:
            print('FFT window: Blackman')
        if self.fft_win == 3:
            print('FFT window: Welch')
        if self.fft_win == 4:
            print('FFT window: Slepian2')
        if self.fft_win == 5:
            print('FFT window: Slepian3')
            
        if self.recovery == 0:
            print('Recovery after power failure: Disabled')
        if self.recovery == 1:
            print('Recovery after power failure: Enabled')

        if self.calibrat == 0:
            print('Absolute calibration: Not available')
        if self.calibrat == 1:
            print('Absolute calibration: Available')

        if self.pow_diag == 0:
            print('Power supply diagnostic: Not installed')
        if self.pow_diag == 1:
            print('Power supply diagnostic: Installed')

        print('Positioner azimuth offset [deg]: {0:.3f}'.format(self.scan_off))

        if self.interlan == 0:
            print('InterLAN status: Detection disabled')
        if self.interlan == 1:
            print('InterLAN status: Autodetection')

        print('Radar IP: ' + self.radar_ip)
        
    def __read_radar_id(self):
        
        if self.__check_connection() == False:
            return
        
        self.swversion = ByteReader._read_float(self)
        self.sbversion = ByteReader._read_int(self)
        self.model     = ByteReader._read_int(self)
        self.year      = ByteReader._read_int(self)
        self.number    = ByteReader._read_int(self)       
        self.customer  = ByteReader._read_string(self)
        self.license   = ByteReader._read_int(self)
        self.scanner   = ByteReader._read_byte(self)
        self.polmode   = ByteReader._read_byte(self)
        self.IFmin     = ByteReader._read_float(self)            
        self.IFmax     = ByteReader._read_float(self)
        self.wavelen   = ByteReader._read_float(self)
        self.ant_d     = ByteReader._read_float(self)
        self.ant_sep   = ByteReader._read_float(self)
        self.ant_g     = ByteReader._read_float(self)
        self.hpbw      = ByteReader._read_float(self)
        self.ant_block = ByteReader._read_float(self)
        self.vrec_g    = ByteReader._read_float(self)
        self.hrec_g    = ByteReader._read_float(self)
        self.fft_win   = ByteReader._read_int(self)           
        self.recovery  = ByteReader._read_byte(self)      
        self.calibrat  = ByteReader._read_byte(self)
        self.pow_diag  = ByteReader._read_byte(self)
        self.scan_off  = ByteReader._read_float(self)
        self.interlan  = ByteReader._read_byte(self)
        self.radar_ip  = ByteReader._read_string(self)

        self.__output()
        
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