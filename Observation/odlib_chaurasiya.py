#Chris is my GOAT
import numpy
import numpy as np
from copy import deepcopy
from numpy.typing import NDArray
from typing import Tuple

# PURPOSE OF THIS CODE: The purpose of this code is to make a library of methods useful for orbit determination to be available for easy access in later coding.
# PROJECT: Orbit Determination Library
# 6/19/2025
# Aaryaman Chaurasiya

def approx_equals(expected: float, actual: float, rel_tol: float = 1e-10, abs_tol: float = 1e-10) -> bool: #I added another optional argument called abs_tol that represents the absolute tolerance.
    '''Tests whether the fractional difference between `expected` and `actual` is less than
    `rel_tol`. Fractional difference formula: |actual - expected| over expected.

    Notes:
    - (Hint: Consider using the function np.abs)
    - This is a very thorough test suite for such a short function! However, it's here to show you
    what sorts of tests are helpful in general.
    '''
    if (np.abs(expected-actual) < abs_tol): #I took the magnitude of the difference between expected and actual with np.abs() and checked if it was less than the absolute tolerance. The if statement evaluated to true, then so did the method.
        return True
    elif (expected == 0): #I checked if the expected value was zero and returned false if it was.
        return False
    elif (np.abs((actual - expected)/expected) < rel_tol): #I checked if the absolute value of the fractional difference was less than the relative tolerance. If so, the method returns true.
        return True
    return False #I returned false if every other case was not met.

def convert_hms_to_deg(hours: float, minutes: float, seconds: float) -> float: #This function converts the three parameters of an hour, minute and second to a float of decical degrees
    '''Converts an angle in degrees, minutes, seconds to decimal degrees
    '''
    hms_dec_deg = 0.0
    # perform angle conversion
    hms_dec_deg = ((hours * 3600 + minutes * 60 + seconds) * 15)/3600 #I converted the hours, minutes and seconds to seconds by multiplying their various factors and then adding them. Then I multiplied by 15 to convert to arcsecond, then I divided by 3600 to get decimal degrees.
    
    # return result
    return hms_dec_deg

def convert_dms_to_deg(degrees: int, minutes: int, seconds: float, is_neg: bool) -> float: #This function converts the three parameters of an degrees, arcminute and arcsecond to a float of decical degrees and assigns a negative sign if appropriate
    '''Converts an angle in degrees, minutes, seconds to decimal degrees
    '''
    dms_dec_deg = 0.0
    # perform angle conversion
    dms_dec_deg = degrees + minutes / 60 + seconds / 3600 #I convert degrees, arcminutes and arcseconds to decimal degrees by adding the three after multiplying them by their various factors
    
    # handle angle sign
    if (is_neg):
        dms_dec_deg *= -1 #if the degree is negative then I muliply the demical degree result by -1

    # return result
    return dms_dec_deg

def parse_ra_string(ra_string: str) -> tuple[int, int, float]: #this function converts an RA string to a tuple of its H, M and S
    '''Parses an RA string into hours, minutes and seconds.
    
    Note that RA strings have the form "HH MM SS.SS"
    '''
    ra_tuple = (int(ra_string[:2]), int(ra_string[3:5]), float(ra_string[6:])) #I used substrings to separate the hours, minutes and seconds since the format was consistent

    return ra_tuple

def parse_dec_string(dec_string: str) -> tuple[int, int, float, bool]: #this function converts an dec string to a tuple of its Deg, M, s, and sign
    '''Parses a dec string into degrees, minutes and seconds. Also returns a boolean flag that
    signals whether 
    
    Note that dec strings have the form "?DD MM SS.S" (where ? is either + or -)
    '''
    negative = False
    if(dec_string[0] == "-"):
        negative = True
    dec_tuple = (int(dec_string[1:3]), int(dec_string[4:6]), float(dec_string[7:]), negative) #I used substrings to separate the degrees, arcminutes and arcseconds since the format was consistent. Furthermore, I specified with a boolean whether the dec was negative.

    return dec_tuple

def convert_radec_str_to_deg(radec_str: str) -> tuple[float, float]: #this function concatenates the strings of the RA and Dec into a tuple
    '''Takes an RA & Dec string in sexigesimal coordinates, parses it, and returns the RA & Dec
    values in decimal degrees.
    '''
    dec_ra_deg_tuple = (convert_hms_to_deg(parse_ra_string(radec_str[0:11])[0], parse_ra_string(radec_str[0:11])[1], parse_ra_string(radec_str[0:11])[2]), convert_dms_to_deg(parse_dec_string(radec_str[12:])[0], parse_dec_string(radec_str[12:])[1], parse_dec_string(radec_str[12:])[2], parse_dec_string(radec_str[12:])[3]))
    #I separated the RA and the Dec by substring and parsed each of those to tuples with the previous methods. Then I converted these tuples to decimal degrees with the previous methods. I then separated the decimal degree values of the RA and Dec into separate tuple indeces.
    return dec_ra_deg_tuple

def deg_to_rad(deg_input: float) -> float:
    return deg_input/180 * np.pi

def rad_to_deg(rad_input: float) -> float:
    return rad_input * 180 / np.pi

def array_approx_equals(arr_expected: NDArray[np.float64], arr_actual: NDArray[np.float64], rel_tol: float = 1e-10, abs_tol: float = 1e-10) -> bool:
    arr_expected_copy = arr_expected.copy()
    arr_expected_copy.flatten
    arr_actual_copy = arr_actual.copy()
    arr_actual_copy.flatten

    if (arr_actual.shape != arr_expected.shape):
        return False
    if (len(arr_actual) != len(arr_actual)):
        return False

    for i in range(len(arr_expected_copy) - 1):
        if (not approx_equals(arr_expected_copy[i], arr_actual_copy[i], rel_tol, abs_tol)):
            return False
    return True



#Exercise 2a: Collaborated with Brad on all exercises for Python 2

def JD_to_LST(julian_day: float, longitude: float) -> float: #I plugged and chugged the formulas to convert JD and Long to LST
    JD_UTZero = np.floor(julian_day - .5) + .5
    frac_day = julian_day - JD_UTZero
    JD_century = (JD_UTZero - 2451545)/36525
    GMST_UTZero = 100.46061837 + 36000.77053608 * JD_century + (3.87933 * 1e-4) * (JD_century ** 2) - (JD_century ** 3 / (3.871 * 1e7))
    GMST_Current = GMST_UTZero + 360.985647366 * frac_day
    LST_data = GMST_Current + longitude
    return LST_data % 360

#Exercise 2b:
#I converted the JD, Lat, Long, RA and Dec to Alt and Az by plugging and chugging the formulas and using my previous function of JD to LST.
def get_altAz(julian_day: float, longitude: float, latitude: float, RA: float, dec: float) -> tuple[float, float]:
    longitude_rad = deg_to_rad(longitude)
    latitude_rad = deg_to_rad(latitude)
    RA_rad = deg_to_rad(RA)
    dec_rad = deg_to_rad(dec)

    hour_angle = JD_to_LST(julian_day, longitude) - RA
    altitude = numpy.arcsin(numpy.sin(dec_rad) * np.sin(latitude_rad) + numpy.cos(dec_rad) * numpy.cos(latitude_rad) * numpy.cos(hour_angle))

    cos = (np.sin(dec_rad) - np.sin(altitude) * np.sin(latitude_rad))/(np.cos(altitude) * np.cos(latitude_rad))
    sin = (-1 * np.cos(dec_rad) * np.sin(hour_angle))/(np.cos(altitude))

    azimuth = np.atan2(sin, cos)

    return[rad_to_deg(altitude), rad_to_deg(azimuth)]

#Exercise 1a:
#I converted the appropriate values to radians and then used a formula me and Brad found online to convert the values.
def get_rect_from_sphr(sphr_coords: NDArray[np.float64]) -> NDArray[np.float64]:
    sphr_rho = sphr_coords[:, 0]
    sphr_phi = deg_to_rad(sphr_coords[:, 1])
    sphr_theta = deg_to_rad(sphr_coords[:, 2])

    x = sphr_rho * np.sin(sphr_phi) * np.cos(sphr_theta)
    y = sphr_rho * np.sin(sphr_phi) * np.sin(sphr_theta)
    z = sphr_rho * np.cos(sphr_theta)

    return np.column_stack((x, y, z)) #Column stack is an array that is vertically stacked

#Exercise 1b:
#I converted the appropriate values to degrees and then used a formula me and Brad found online to convert the values.
def get_sphr_from_rect(rect_coords: NDArray[np.float64]) -> NDArray[np.float64]:
    x = rect_coords[:, 0]
    y = rect_coords[:, 1]
    z = rect_coords[:, 2]
    
    sphr_rho = np.sqrt(x**2 + y**2 + z**2)
    sphr_phi = rad_to_deg(np.arccos(np.divide(z, sphr_rho, where = sphr_rho != 0))) % 360
    sphr_theta = rad_to_deg(np.atan2(y, x)) % 360

    return np.column_stack((sphr_rho, sphr_phi, sphr_theta)) #Column stack is an array that is vertically stack

def dec_to_RA(raDec: float, roundIndex: int) -> str: #I converted decimal ra to ra in a string
    raDec = raDec / 15
    raDecHour = int(raDec)
    raDecMin = int((raDec % 1) * 60)
    raDecSec = round((((raDec % 1) * 60) % 1) * 60, roundIndex)
    
    raDecHourStr = str(raDecHour)
    raDecMinStr = str(raDecMin)
    raDecSecStr = str(raDecSec)

    if(raDecHour < 10):
            raDecHourStr = f"0{raDecHourStr}"
    
    if(raDecMin < 10):
            raDecMinStr = f"0{raDecMinStr}"

    if(raDecSec < 10):
            raDecSecStr = f"0{raDecSecStr}"

    return f"{raDecHourStr}:{raDecMinStr}:{raDecSecStr}"

def dec_to_Dec(DecDec: float, roundIndex: int) -> str: #This method converts decimal dec to dec in a string
    DecDecHour = int(DecDec)
    DecDecMin = int((DecDec % 1) * 60)
    DecDecSec = round((((DecDec % 1) * 60) % 1) * 60, roundIndex)

    DecDecHourStr = str(DecDecHour)
    DecDecMinStr = str(DecDecMin)
    DecDecSecStr = str(DecDecSec)

    if(DecDecHour < 10):
            DecDecHourStr = f"0{DecDecHourStr}"
    
    if(DecDecMin < 10):
            DecDecMinStr = f"0{DecDecMinStr}"

    if(DecDecSec < 10):
            DecDecSecStr = f"0{DecDecSecStr}"

    return f"{DecDecHourStr}:{DecDecMinStr}:{DecDecSecStr}"

def convert_hms_to_sec(hours, mins, secs):
    return hours / 3600 + mins / 60 + secs

def convert_dms_to_sec(deg, amin, asec):
     return deg / 60 + amin/60 + asec