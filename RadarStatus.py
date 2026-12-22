from ByteReader import *

class Status(ByteReader):
    
    def __init__(self,byte_input,SuppressOutput = False):
        
        self.__suppressout = SuppressOutput
        ByteReader.__init__(self,byte_input)
        self.__read_radar_status()
        
    def __check_connection(self):
        
        self.connection = ByteReader._read_byte(self)      
        
        if self.connection == 0:
            if self.__suppressout == False:
                print('The HOST is not connected to the radar')
            return False
        
        if self.connection != 1:
            if self.__suppressout == False:
                print('Invalid responce: ',self.connection)
            return False
        
        if self.__suppressout == False:
            print('The HOST is connected to the radar')
        return True
    
    def __output_status(self):
        
        if self.__suppressout:
            return
        
        if self.connection == 0:
            print('The HOST is not connected to the radar')
            return
        
        if self.connection != 1:
            print('Invalid responce')
            return
        
        if self.status == 1:
            print('The radar is in STANDBY mode')

        if self.status == 2:
            print('Measurement running')

        if self.status == 3:
            print('Zero calibration running')

        if self.status == 4:
            print('Absolute calibration running')

        if self.status == 5:
            print('Transmitter calibration running')
            
        if self.status == 2 or self.status == 3 or self.status == 5:
            
            print('Number of MDFs in current measurement: {}'.format(self.mdf_num))
            
            for i in range(self.mdf_num):
                
                print('MDF {}: '.format(i+1) + self.mdf_name[i])
                
            if self.mdf_num > 1:
                
                print('MBF: ' + self.mbf_name)
                print('Number of repetitions in batch: {}'.format(self.RepN))
                print('Current batch repetition index: {}'.format(self.CurRep))
                print('Current MDF index: {}'.format(self.CurMDF))
                
        if self.hierarchy == 0:
            print('Single radar')

        if self.hierarchy == 1:
            print('Dual radar, radar is in Master mode')

        if self.hierarchy == 2:
            print('Dual radar, radar is in Slave mode')
            
        
    def __read_radar_status(self):
        
        if self.__check_connection() == False:
            return
        
        self.status = ByteReader._read_byte(self)

        if self.status == 2 or self.status == 3 or self.status == 5:

            self.mdf_num = ByteReader._read_int(self)

            self.mdf_name = []
            
            for i in range(self.mdf_num):
                
                self.mdf_name.append(ByteReader._read_string(self)) 

            if self.mdf_num > 1:

                self.mbf_name = ByteReader._read_string(self)
                self.RepN     = ByteReader._read_int(self)
                self.CurRep   = ByteReader._read_int(self)
                self.CurMDF   = ByteReader._read_int(self)

        self.hierarchy = ByteReader._read_byte(self)
        
        self.__output_status()