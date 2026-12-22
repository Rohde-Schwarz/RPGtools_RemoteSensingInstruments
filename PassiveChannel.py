from ByteReader import *

class PassiveChannel(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
    
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        
        self.connection = ByteReader._read_byte(self)  
        
        if self.connection == 1:
            self.__read_passive_channel_data()
        else:        
            print('The HOST is not connected to the radar')
            return
        
    def __read_passive_channel_data(self):
        
        self.channel_voltage    = ByteReader._read_float(self)
        self.channel_TB         = ByteReader._read_float(self)
        self.LWP                = ByteReader._read_float(self)