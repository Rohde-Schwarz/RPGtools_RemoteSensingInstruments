import struct
from array import array

class ByteReader:
    
    def __init__(self,byte_input,start_idx = 1):
        
        # index starts from 1 because the 0th byte 
        # in the host response repeats the requested command
        # This repeated byte is checked
        # in the __check_first_byte_of_responce fucntion
        # of the Client class (see below in this module)
        self.__i     = start_idx;
        self.__input = byte_input;
        
    def __get_byte_num(self,value_type):
        
        # float, integer, unsigned integer
        if value_type in ('f','i','I'): 
            return 4 # [bytes]
        
        # byte
        if value_type == 'b':
            return 1 # [byte]
            
        # short integer, unsigned short integer
        if value_type in ('h','H'):
            return 2 # [bytes]
        
        if value_type in ('q','Q'):
            return 8 # [bytes]
        
        raise Exception("Unknown variable type")
        
    def __read_single_value(self,value_type,endian = '<'):
        
        V = self.__read_vector(value_type,1,endian = endian)
        
        return V[0]
    
    def __read_vector(self,value_type,value_num,endian = '<'):
        
        size     = self.__get_byte_num(value_type)
        firstidx = self.__i
        lastidx  = self.__i + value_num * size         
        
        F = struct.unpack(value_type * value_num,self.__input[firstidx:lastidx])
        
        self.__i += value_num * size
        
        return F
        
    def _read_float(self):
        
        try:
            return self.__read_single_value('f')
        except:
            raise Exception('ByteReader: Cannot read a float')
            
    def _read_unsigned_short(self):
        
        try:
            return self.__read_single_value('H')
        except:
            raise Exception('ByteReader: Cannot read a float')
            
    def _read_unsigned_int(self):
        
        try:
            return self.__read_single_value('I')
        except:
            raise Exception('ByteReader: Cannot read a float')
        
    def _read_int(self):
        
        try:
            return self.__read_single_value('i')
        except:
            raise Exception('ByteReader: Cannot read an integer')
            
    def _read_int_big_endian(self):
        
        try:
            return self.__read_single_value('i','>')
        except:
            raise Exception('ByteReader: Cannot read an integer')
            
    def _read_int_little_endian(self):
        
        try:
            return self.__read_single_value('i','<')
        except:
            raise Exception('ByteReader: Cannot read an integer')
            
    def _read_long_long(self):
        
        try:
            return self.__read_single_value('q')
        except:
            raise Exception('ByteReader: Cannot read long long')
    
    def _read_byte(self):
        
        try:
            return self.__read_single_value('b')
        except:
            raise Exception('ByteReader: Cannot read a byte')
    
    def _read_string(self):

        try:
            for j in range(self.__i,len(self.__input)):
                if self.__input[j] == 0:
                    break
                    
            s = self.__input[self.__i:j].decode('UTF-8')
            self.__i = j + 1
            return s
        except:
            raise Exception('ByteReader: Cannot read a string')
            
    def _read_null_separated_strings_to_list(self):
        
        try:
            a = self.__input[self.__i:].decode('UTF-8')
            b = a.split('\x00')
            return b
        except:
            raise Exception('ByteReader: Cannot read strings')
            
    def _read_float_vector(self,value_num):
        
        try:
            return self.__read_vector('f',value_num)
        except:
            raise Exception('ByteReader: Cannot read float vector')
            
    def _read_int_vector(self,value_num):
        
        try:
            return self.__read_vector('i',value_num)
        except:
            raise Exception('ByteReader: Cannot read int vector')
            
    def _read_byte_vector(self,value_num):
        
        try:
            return self.__read_vector('b',value_num)
        except:
            raise Exception('ByteReader: Cannot read byte vector')
            
    def _read_short_int_vector(self,value_num):
        
        try:
            return self.__read_vector('h',value_num)
        except:
            raise Exception('ByteReader: Cannot read short int vector')