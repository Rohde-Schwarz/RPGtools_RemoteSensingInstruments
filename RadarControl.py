import socket
import sys
import mmap
import math

import time

from array import array
from pathlib import Path 

from MDFList        import *
from RadarStatus    import *        
from RadarID        import *
from ScannerStatus  import *        
from HouseKeeping   import *
from PassiveChannel import *
from LastSample     import *    
        
class Client(Status):
    
    def __init__(self,HostIP,Port,Password,SuppressOutput = True):
        
        self.__HostIP = ""
        self.__Port   = 0
        self._PWC    = 0
        
        self.__suppressoutput = SuppressOutput
        
        try:
            socket.inet_aton(HostIP)
        except socket.error:
            raise Exception('Not a valid IP4 address')

        if not isinstance(Port,int):
            raise Exception('The Port input variable must be an integer')

        if Port < 0 or Port > 65535:
            raise Exception('The HostIP input variable must be in the range from 0 to 65535')      
        
        self.__HostIP = HostIP
        self.__Port   = Port
        self._PWC    = self.__get_password_code(Password)
        
    def __get_password_code(self,password):
        
        passcode = 0
        password = password.upper()
        
        for i in range(len(password)):
            passcode = passcode + ord(password[i]) * (i+1)**2
           
        return(passcode)
    
    def send_bytearray(self,content):
        
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            
            try:
                s.connect((self.__HostIP,self.__Port))
            except socket.error:
                raise Exception('Cannot connect to the server')
                
            s.sendall(content)
            
            data = bytearray()
            
            while True:
                packet = s.recv(1024)
                if not packet:
                    break
                data.extend(packet)
            
            # if self.__check_first_byte_of_responce(data,content[0]) == False:
            #     return None
            
            return data
    
    def __send_receive(self,msgcode,filename = None,length = None,content = None):
        
        MESSAGE = self.__form_request_message(msgcode,filename = filename,length = length,content = content)
        
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            
            try:
                s.connect((self.__HostIP,self.__Port))
            except socket.error:
                raise Exception('Cannot connect to the server')
                
            s.sendall(MESSAGE)
            
            data = bytearray()
            
            while True:
                packet = s.recv(1024)
                if not packet:
                    break
                data.extend(packet)
            
            if self.__check_first_byte_of_responce(data,msgcode) == False:
                return None
            
            return data
        
    def __check_first_byte_of_responce(self,responce,msgcode):
        
        if responce[0] == 253:
            if self.__suppressoutput == False:
                print('The requested command is not known')
            return False
                
        if responce[0] == 255:
            if self.__suppressoutput == False:
                print('The password is wrong')
            return False
            
        if responce[0] is not msgcode:
            if self.__suppressoutput == False:
                print('Invalid responce')
            return False
        
        return True
    
    def __form_request_message(self,msgcode,filename = None,length = None,content = None):
    
        MESSAGE = (msgcode).to_bytes(1,byteorder='little') + \
                  (self._PWC).to_bytes(4,byteorder='little') 
        
        if filename is not None:
            MESSAGE += bytearray(filename + chr(0),'utf-8')
            
        if length is not None:
            MESSAGE += (length).to_bytes(4,byteorder='little') + \
            bytearray(content) 
            
        return MESSAGE
        
    def get_radar_status(self):
        
        try:
            # Form the request message, 173 is the command code from the software manual      
            d = self.__send_receive(173)       
            S = Status(d,self.__suppressoutput)
            return S
        except:
            print('Cannot get radar status')
            return None
        
    def scanner_status(self):
        # Form the request message, 179 is the command code ('Scanner status') from the software manual  
        d = self.__send_receive(179)
        S = ScannerStatus(d,self.__suppressoutput)
        return S
    
    def move_scanner(self,TargetEI,TargetAz,ElSpeed = 4.0,AzSpeed = 4.0):
        
        try:
            
            d = self.scanner_status()
            
            elv_diff = abs(d.Elevation - TargetEI)
            azm_diff = abs(d.Azimuth   - TargetAz)
            
            if self.move_scanner_non_blocking(TargetEI,TargetAz,ElSpeed = ElSpeed,AzSpeed = AzSpeed) == False:
                return
                
            while True:
                
                d = self.scanner_status()
                time.sleep(0.5)
                if (d.ActiveEl == 0) & (d.ActiveAz == 0) & (abs(d.Azimuth-TargetAz) <= 0.05) &  (abs(d.Elevation-TargetEI) <= 0.05):
                    if self.__suppressoutput == False:
                        print('Radar scanner reached the scanning position')
                        
                    break
                    
                # this is to avoid overshooting in elevation    
                if abs(d.Elevation - TargetEI) <= elv_diff + 0.02:
                    elv_diff = abs(d.Elevation - TargetEI)
                else:
                    if self.__suppressoutput == False:
                        print('Overshooting in elevation')
                    
                    self.scanner_emergency_stop()
                    time.sleep(1)
                    
                    d = self.scanner_status()
                    elv_diff = abs(d.Elevation - TargetEI)
                    azm_diff = abs(d.Azimuth   - TargetAz)
                    self.move_scanner_non_blocking(TargetEI,TargetAz,ElSpeed = ElSpeed,AzSpeed = AzSpeed)                    
                
                # this is to avoid overshooting in azimuth
                if abs(d.Azimuth   - TargetAz) <= azm_diff+0.02:
                    azm_diff = abs(d.Azimuth   - TargetAz)
                else:
                    if self.__suppressoutput == False:
                        print('Overshooting in azimuth')
                        
                    self.scanner_emergency_stop()
                    time.sleep(1)
                    
                    d = self.scanner_status()
                    elv_diff = abs(d.Elevation - TargetEI)
                    azm_diff = abs(d.Azimuth   - TargetAz)
                    self.move_scanner_non_blocking(TargetEI,TargetAz,ElSpeed = ElSpeed,AzSpeed = AzSpeed)                    
                
        except:
            raise Exception('.')
            print('Failed to move radar scanner')
            return None
        
    def move_scanner_non_blocking(self,TargetEI,TargetAz,ElSpeed = 4.0,AzSpeed = 4.0):
        
        TargetEI = round(TargetEI,2)
        TargetAz = round(TargetAz,2)
        ElSpeed  = round(ElSpeed,2)
        AzSpeed  = round(AzSpeed,2)

        if self.__suppressoutput == False:
            print('non blocking move',TargetEI,TargetAz,ElSpeed,AzSpeed)
        
        MESSAGE = (180).to_bytes(1,byteorder='little') + \
                  (self._PWC).to_bytes(4,byteorder='little') + \
                  struct.pack('<f',TargetEI) + \
                  struct.pack('<f',ElSpeed) + \
                  struct.pack('<f',TargetAz) + \
                  struct.pack('<f',AzSpeed)
        
        try:
            
            d = self.scanner_status()
     
            if (d.ActiveEl == 0) & (d.ActiveAz == 0) & (round(abs(d.Azimuth-TargetAz),3) <= 0.05) &  (round(abs(d.Elevation-TargetEI),3) <= 0.05):

                if self.__suppressoutput == False:
                    print('Radar scanner is already in the target position')
                return False
    
            self.send_bytearray(MESSAGE)
        
            return True
                
        except:
            
            raise Exception('Failed to initiate the radar scanner movement')
            

    def start_radar_measurements(self,mdf_name):
        
        try:
            # Form the request message, 171 is the command code from the software manual      
            d = self.__send_receive(171,filename = mdf_name)
            
            if self.__suppressoutput == False:
            
                if d[1] == 0:
                    print('Host is not connected to radar')

                if d[1] == 1:
                    print('radar in STANDBY mode: starting measurement')

                if d[1] == 2:
                    print('radar not in STANDBY mode')

                if d[1] == 3:
                    print('Specified MDF/MBF path not valid')

                if d[1] == 4:
                    print('Host is connected to Slave radar. Slave cannot start measurement')
                
            return d[1]
        except:
            print('Failed to start radar measurements')
            return None
                
    def terminate_radar_measurements(self):
        
        try:
            # Form the request message, 170 is the command code from the software manual      
            d = self.__send_receive(170)
            
            if self.__suppressoutput == False:
                
                if d[1] == 0:
                    print('Host is not connected to radar')

                if d[1] == 1:
                    print('no measurement running, STANDBY mode')

                if d[1] == 2:
                    print('running measurement will be terminated')

                if d[1] == 3:
                    print('cannot terminate: zero calibration running')

                if d[1] == 4:
                    print('no measurement: absolute calibration running')

                if d[1] == 5:
                    print('cannot terminate: transmitter power calibration running')

                if d[1] == 6:
                    print('Host is connected to Slave radar! Slave cannot terminate measurement')
                    
            return d[1]
        except:
            print('Failed to terminate radar measurements')
            return None
        
    def set_inclination_sensor_offsets(self,ElOffs, ElOffsAx):
        
        # Form the request message, 184 is the command code from the software manual to control the blower (to turn it on/off)
        
        MESSAGE = (184).to_bytes(1,byteorder='little') + \
                  (self._PWC).to_bytes(4,byteorder='little') + \
                  struct.pack('<f',ElOffs) + \
                  struct.pack('<f',ElOffsAx)
            
        msg = self.send_bytearray(MESSAGE)
        return msg
            
        #print(MESSAGE)
        
        #try:
     
            #self.send_bytearray(MESSAGE)
            
        #except:
            #print('Failed to inclination sensor offsets')
            #return None

        
    def control_blower(self,BlwMode):
        
        # Form the request message, 185 is the command code from the software manual to control the blower (to turn it on/off)
        
        if (BlwMode != 0) & (BlwMode != 1):
            
            print('BlwMode must be either 1 (on) or 0 (off)')
            return None
        
        MESSAGE = (185).to_bytes(1,byteorder='little') + \
                  (self._PWC).to_bytes(4,byteorder='little') + \
                  (BlwMode).to_bytes(1,byteorder='little')
        
        # try:
        msg = self.send_bytearray(MESSAGE)
        return msg
            
        # except:
            # print('Failed to control a blower')
            # return None
                
    def start_radar_measurements_local_mdf(self,filename):
        
        try:
            if not isinstance(filename,str):
                print('mdf_name must be a string')

            if not Path(filename).is_file():
                print('MDF file is not found')
        
            f = open(filename,'r')
            read_data = f.read()
            m = mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)    
            f.close()
            
            d = self.__send_receive(172,filename = filename,length = len(read_data),content = m)
            
            if d[1] == 0:
                print('Host is not connected to radar')

            if d[1] == 1:
                print('radar in STANDBY mode: starting measurement')

            if d[1] == 2:
                print('radar not in STANDBY mode')

            if d[1] == 3:
                print('Host is connected to Slave radar. Slave cannot start measurement')
                
            return d[1]
        except:
            print('Failed to start radar measurements from local mdf')
            return None

                
    def get_mdf_list(self):
    
        try:
            d = self.__send_receive(174)           
            R = MDFList(d,self.__suppressoutput)
            return R
        except:
            print('Failed to get MDF list')  
            return None
                
    def get_radar_id(self):
    
        try:
            d = self.__send_receive(175)
            R = RadarID(d,self.__suppressoutput)
            return R
        except:
            print('Failed to get radar id')
            return None

                
    def install_local_mdf(self,filename):
        
        try:
            if not isinstance(filename,str):
                print('mdf_name must be a string')

            if not Path(filename).is_file():
                print('MDF file is not found')

            f = open(filename,'r')
            read_data = f.read()
            m = mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)    
            f.close()
        
            a = filename.split('\\')
            
            d = self.__send_receive(176,filename = a[-1] + chr(0),length = len(read_data),content = m)
            
            if d is None:
                return False
            
            if self.__suppressoutput == False: 
                print('The file has been successfully transferred')
                
            return True
        except:
            print('Failed to install mdf on the radar')
            return False
                
    def get_last_sample(self):
        
        d = self.__send_receive(177)
        S = LastSample(d,self.__suppressoutput)
        return S
    
    def get_housekeeping(self):
        
        d = self.__send_receive(178)
        S = HouseKeeping(d,self.__suppressoutput)
        return S    
    
    def set_elevation_0(self):
        # Form the request message, 182 is the command code ('Set current elevation to 0') from the software manual 
        d = self.__send_receive(182)
        
    def set_azimuth_0(self):
        # Form the request message, 183 is the command code ('Set current azimuth to 0') from the software manual 
        d = self.__send_receive(183)
        
    def get_passive_channel_data(self):
        # Form the request message, 186 is the command code ('Get passive channel data') from the software manual 
        d = self.__send_receive(186)
        S = PassiveChannel(d,self.__suppressoutput)
        return S
    
    def scanner_emergency_stop(self):
        # Form the request message, 181 is the command code ('Emergency stop') from the software manual 
        print('Scaner emergency stop called')
        d = self.__send_receive(181)
        
                
def get_radar_status(HOSTIP,PORT,PASSWORD):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.get_radar_status()
	
def start_radar_measurements(HOSTIP,PORT,PASSWORD,MDF_FILENAME):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.start_radar_measurements(MDF_FILENAME)
	
def start_radar_measurements_local_mdf(HOSTIP,PORT,PASSWORD,MDF_FILENAME):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.start_radar_measurements_local_mdf(MDF_FILENAME)
	
def terminate_radar_measurements(HOSTIP,PORT,PASSWORD):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.terminate_radar_measurements()
    
def get_mdf_list(HOSTIP,PORT,PASSWORD):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.get_mdf_list()
    
def get_radar_id(HOSTIP,PORT,PASSWORD):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.get_radar_id()
    
def install_local_mdf(HOSTIP,PORT,PASSWORD,MDF_FILENAME):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.install_local_mdf(MDF_FILENAME)
    
def get_last_sample(HOSTIP,PORT,PASSWORD):
	
	PORT     = int(PORT)
	
	X = Client(HOSTIP,PORT,PASSWORD,SuppressOutput = False)
	X.get_last_sample()

if __name__ == '__main__':
    
    status = False
    
    if len(sys.argv) > 1:
        if sys.argv[1] == "get_radar_status":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py get_radar_status HOSTIP PORT PASSWORD')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    status = True

        if sys.argv[1] == "start_radar_measurements":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py start_radar_measurements HOSTIP PORT PASSWORD MDF_FILENAME')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    print('MDF_FILENAME is a string with a MDF/MBF filename on the host PC in the format *.MDF/*.MBF. The string can also contain the full path if the needed file is not in the default MDF / MBF directory.')
                    print('In order to get the list of available MDF/MBF files in the default MDF / MBF directory, refer to the get_mdf_list command.')
                    status = True

        if sys.argv[1] == "start_radar_measurements_local_mdf":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py start_radar_measurements_local_mdf HOSTIP PORT PASSWORD MDF_FILENAME')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    print('MDF_FILENAME is a string with a MDF/MBF filename on the local PC in the format path/*.MDF (path/*.MBF). The string must contain the full path. The MDF/MBF file will be transferred to the host PC and launched. Please note, that the file will NOT be stored in the default MDF/MBF folder on the host PC.')
                    status = True

        if sys.argv[1] == "terminate_radar_measurements":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py terminate_radar_measurements HOSTIP PORT PASSWORD')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    status = True

        if sys.argv[1] == "get_mdf_list":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py get_mdf_list HOSTIP PORT PASSWORD')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    status = True

        if sys.argv[1] == "get_radar_id":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py get_radar_id HOSTIP PORT PASSWORD')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    status = True

        if sys.argv[1] == "install_local_mdf":
            if len(sys.argv) == 3:
                if sys.argv[2] == "help":
                    print('\nCommand template:\n')
                    print('python RadarControl.py install_local_mdf HOSTIP PORT PASSWORD MDF_FILENAME')
                    print('\nHOSTIP is the IP address of the host PC in format a.b.c.d, where a,b,c,d are numbers from 0 to 255.')
                    print('PORT is the port of the Data Server on the host PC. Must be a positive integer number.')
                    print('PASSWORD is a string with the User Password. If the user password is not set, type any symbol.')
                    print('MDF_FILENAME is a string with a MDF/MBF filename on the local PC in the format path/*.MDF (path/*.MBF). The string must contain the full path. The MDF/MBF file will be transferred and stores in the default MDF/MBF folder on the host PC. Please note, that the measurements will NOT be started. Please refer to the start_radar_measurements command.')
                    status = True

    if len(sys.argv) == 5:
        globals()[sys.argv[1]](sys.argv[2],sys.argv[3],sys.argv[4])
        status = True
    
    if len(sys.argv) == 6:
        globals()[sys.argv[1]](sys.argv[2],sys.argv[3],sys.argv[4],sys.argv[5])
        status = True

    if status == False:
        print('\nError: Wrong input variables.\n')
        print('The command line interface of the RadarControl module supports the following commands:\n')
        print('get_radar_status')
        print('start_radar_measurements')
        print('start_radar_measurements_local_mdf')
        print('terminate_radar_measurements')
        print('get_mdf_list')
        print('get_radar_id')
        print('install_local_mdf')

        print('\nIn order to get help for a certain command use the following command:')
        print('python RadarControl.py CommandName "help"')