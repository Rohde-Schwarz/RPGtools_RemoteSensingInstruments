from ByteReader import *

class MDFList(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        self.__read_mdf_list()
        
    def __output(self):
        
        if self.__suppressout:
            return
        
        print('\nList of MDF files on the host PC: \n')

        for mdf in self.mdf_list:
            print(mdf)
        
    def __read_mdf_list(self):
        
        self.mdf_num  = ByteReader._read_int(self)
        self.mdf_list = ByteReader._read_null_separated_strings_to_list(self)
        self.__output()    
        

class Scan:
    
    def __init__(self,elv = 90,azm = 0,elv_target = None,azm_target = None,elv_spd = 1.0,azm_spd = 1.0):
        
        if elv < 0.0 or elv > 180.0:
            
            raise Exception('Wrong elevation')
            
        if azm < 0.0 or azm > 360.0:
            
            raise Exception('Wrong azimuth')
            
        if elv_target is not None:
            
            if elv_target < 0.0 or elv_target > 180.0:

                raise Exception('Wrong target elevation')
        
        if azm_target is not None:
            
            if azm_target < 0.0 or azm_target > 360.0:
            
                raise Exception('Wrong target azimuth')
            
        if elv_spd < 0.0 or elv_spd > 5.0:
            
            raise Exception('Wrong elevation speed')
            
        if azm_spd < 0.0 or azm_spd > 5.0:
            
            raise Exception('Wrong azimuth speed')
                   
        # constant angle
        if elv_target is None and azm_target is None:
            
            self.ScanType = 0
            self.ConstEl  = elv
            self.ConstAz  = azm
            
            return
            
        if elv_target is None or azm_target is None:
            
            raise Exception('Wrong targets')
            
        self.ScanType = 1
        self.ScanMode = 0

        self.ScanStartEl   = elv
        self.ScanStopEl    = elv_target
        self.ScanIncEl     = 0
        self.ScanSpeedEl   = elv_spd

        self.ScanStartAz   = azm
        self.ScanStopAz    = azm_target
        self.ScanIncAz     = 0
        self.ScanSpeedAz   = azm_spd
            
class MeasDefFile:
    
    def __init__(self):
        
        self.__filecode = 48856
        
    def __write_to_file(self,file_id,var_type,val_list):
        
        A = array(var_type, val_list)
        A.tofile(file_id)
        
    def create(self, \
               filename,  \
               chirp_prg, \
               scan, \
               cal_int    = 3600,
               timing     = False, \
               duration   = 3600, \
               filelen    = 3600, \
               start      = False, \
               start_time = 0, \
               trig       = 0, \
               LV0        = True,
               LV1        = True, \
               NoiseT     = 6.0,
               windfunc   = 4,
               prefix     = ''):
        
        SpecCmp = True
        
        # general scans must be limited in time
        if scan.ScanType == 1 and timing == True:
            timing = False
        
        output_file = open(filename,'wb')
        
        self.__write_to_file(output_file,'i',[self.__filecode, chirp_prg, cal_int])
        self.__write_to_file(output_file,'b',[LV0, LV1, SpecCmp, 0, 0, 0, 0])
        self.__write_to_file(output_file,'f',[NoiseT])
        self.__write_to_file(output_file,'b',[scan.ScanType])
        
        if scan.ScanType == 0:
            self.__write_to_file(output_file,'f',[scan.ConstEl,scan.ConstAz])
            
        if scan.ScanType == 1:
            self.__write_to_file(output_file,'b',[scan.ScanMode])
            self.__write_to_file(output_file,'i',[1])
            self.__write_to_file(output_file,'f',[scan.ScanStartEl,scan.ScanStopEl,scan.ScanIncEl,scan.ScanSpeedEl,scan.ScanStartAz,scan.ScanStopAz,scan.ScanIncAz,scan.ScanSpeedAz])
            self.__write_to_file(output_file,'b',[0])
            self.__write_to_file(output_file,'i',[1, 0, 0, 1])
            
        self.__write_to_file(output_file,'b',[timing])
        
        if timing == False:
            self.__write_to_file(output_file,'i',[duration])
            self.__write_to_file(output_file,'i',[len(prefix)+1])
            self.__write_to_file(output_file, 'b', list(prefix.encode('utf-8')) + [0])
            
        if timing == True:
            self.__write_to_file(output_file,'i',[filelen])
            
        self.__write_to_file(output_file,'b',[start])
        
        if start == 1:
            self.__write_to_file(output_file,'i',[start_time, trig])
            
        self.__write_to_file(output_file,'i',[windfunc, 1000])
        
        output_file.close()
        
    def output(self):
        
        if self.filecode != self.__filecode:
            print("No loaded MDF file")
            return
        
        print("Chirp generator Program Index: ",self.CGProgNo)
        print("Calibration interval [s]: ",self.ZeroCallInt)
        print("Store LV0: ",self.Lev0Ena)
        print("Store LV1: ",self.Lev1Ena)
        print("Spectral compression: ",self.SpecCompEna)
        print("Store polarimetric spectral parameters in LV0: ",self.SpecParLV0Ena)
        print("File Backup: ",self.FileBackupEna)
        print("Antialiasing: ",self.AntiAliasEna)
        print("Suppress Power Leveling: ",self.PowLevSupEna)
        print("Noise Threshold Factor: ",self.NoiseThresh)
        
        if self.ScanType == 0:
            print('Radar operates at elevation {0:.1f} and azimuth {0:.1f} deg'.format(self.ConstEl,self.ConstAz))
            
        if self.ScanType == 1:
            print("Radar performs a general scan")
            
            if self.ScanMode == 0:
                print("Scan Mode: Continuous ")
                
            if self.ScanMode == 1:
                print("Scan Mode: Discrete, stop at each sample ")
                
            for i in range(self.ScanCnt):
                
                print('Scan index: ',i)
                print('Elevation from {0:.1f} to {1:.1f} deg'.format(self.ScanStartEl[i],self.ScanStopEl[i]))
                print('Elevation increment angle [deg]: ',self.ScanIncEl[i])
                print('Elevation speed [deg/s]: ',self.ScanSpeedEl[i])
                print('Azimuth from {0:.1f} to {1:.1f} deg'.format(self.ScanStartAz[i],self.ScanStopAz[i]))
                print('Azimuth increment angle [deg]: ',self.ScanIncAz[i])
                print('Azimuth speed [deg/s]: ',self.ScanSpeedAz[i])
                
            for i in range(self.FrameCnt):
                
                print('Frame index: ',i)
                print('Frame start scan: ',self.FrameStartScn[i])
                print('Frame stop scan: ',self.FrameStopScn[i])
                print('Frame repetition number: ',self.FrameRep[i])
            
        if self.Timing == 0:
            
            print('Limited measurement')
            print('Duration [s]: ',self.Duration)
            
        if self.Timing == 1:
            
            print('Unlimited measurement')
            print('File Lenght [s]',self.FileLen)
            
        if self.MeasStart == 1:
            
            print('Start time: ',self.StartTime)
            print('Trigger condition: ',self.TrigCond)

        if self.WindFunc == 0:
            
            print('Window Function: Rectangle')
            
        if self.WindFunc == 1:
            
            print('Window Function: Parzen')
            
        if self.WindFunc == 2:
            
            print('Window Function: Blackman')
            
        if self.WindFunc == 3:
            
            print('Window Function: Welch')
            
        if self.WindFunc == 4:
            
            print('Window Function: Slepian2')
            
        if self.WindFunc == 5:
            
            print('Window Function: Slepian3')
            
        print('ADC voltage range [V]: ',self.ADCVoltRng/1000)
        
    def read(self,filepath):
        
        with open(filepath, mode='rb') as file:
            
            data = file.read()
            
            R = ByteReader(data,0)
            
            self.filecode = R._read_int()
            
            if self.filecode != 48856:
                raise Exception("Filecode does not correspond to MDF format")
            
            self.CGProgNo      = R._read_int()
            self.ZeroCallInt   = R._read_int()
            self.Lev0Ena       = R._read_byte()
            self.Lev1Ena       = R._read_byte()
            self.SpecCompEna   = R._read_byte()
            self.SpecParLV0Ena = R._read_byte()
            self.FileBackupEna = R._read_byte()
            self.AntiAliasEna  = R._read_byte()
            self.PowLevSupEna  = R._read_byte()
            self.NoiseThresh   = R._read_float()
            self.ScanType      = R._read_byte()
            
            if self.ScanType == 0:
                self.ConstEl = R._read_float()
                self.ConstAz = R._read_float()
                
            if self.ScanType == 1:
                self.ScanMode = R._read_byte()
                self.ScanCnt  = R._read_int()
                
                self.ScanStartEl = []
                self.ScanStopEl  = []
                self.ScanIncEl   = []
                self.ScanSpeedEl = []
                self.ScanStartAz = []
                self.ScanStopAz  = []
                self.ScanIncAz   = []
                self.ScanSpeedAz = []
                self.AzWindAlign = []

                for i in range(self.ScanCnt):
                    self.ScanStartEl.append(R._read_float())
                    self.ScanStopEl.append(R._read_float())
                    self.ScanIncEl.append(R._read_float())
                    self.ScanSpeedEl.append(R._read_float())
                    self.ScanStartAz.append(R._read_float())
                    self.ScanStopAz.append(R._read_float())
                    self.ScanIncAz.append(R._read_float())
                    self.ScanSpeedAz.append(R._read_float())
                    self.AzWindAlign.append(R._read_byte())
                    
                self.FrameCnt  = R._read_int()
                
                self.FrameStartScn = []
                self.FrameStopScn  = []
                self.FrameRep      = []
                
                for i in range(self.FrameCnt):
                    
                    self.FrameStartScn.append(R._read_int())
                    self.FrameStopScn.append(R._read_int())
                    self.FrameRep.append(R._read_int())
                    
            self.Timing = R._read_byte()
            
            if self.Timing == 0:
                
                self.Duration  = R._read_int()
                self.BaseNmLen = R._read_int()
                
            if self.Timing == 1:
                
                self.FileLen = R._read_int()
                
            self.MeasStart = R._read_byte()
            
            if self.MeasStart == 1:
                
                self.StartTime = R._read_int()
                self.TrigCond  = R._read_int()
                
            self.WindFunc   = R._read_int()
            self.ADCVoltRng = R._read_int()