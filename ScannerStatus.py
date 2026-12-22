from ByteReader import *

class ScannerStatus(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__supressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        
        self.__read()
        
    def __read(self):
        
        self.scanner_exist     = ByteReader._read_byte(self)
        
        if self.scanner_exist == 0:
            return
        
        self.scanner_connected = ByteReader._read_byte(self)
        
        self.ActiveEl  = ByteReader._read_byte(self)
        self.ActiveAz  = ByteReader._read_byte(self)
        
        self.Elevation = ByteReader._read_float(self)
        if self.__supressout == False:
            print('Elevation angle = ', self.Elevation)
            
        self.Azimuth   = ByteReader._read_float(self)
        
        if self.__supressout == False:
            print('Azimuth angle = ', self.Azimuth)
            
        self.TargetEl  = ByteReader._read_float(self)
        self.TargetAz  = ByteReader._read_float(self)
        self.ElSpeed   = ByteReader._read_float(self)
        self.AzSpeed   = ByteReader._read_float(self)
        
        if self.__supressout == False:
            if (self.ActiveEl == 1) | (self.ActiveAz == 1):
                print('Radar is scanning')
            else:
                print('Radar is NOT scanning')