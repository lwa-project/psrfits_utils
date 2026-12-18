#include "Python.h"
#include "psrfits.h"

void convert2_float_array(float *output, PyObject *input, int size);
void convert2_double_array(double *output, PyObject *input, int size);
void print_float_array(float *input, int size);
void print_double_array(double *input, int size);
unsigned char *convert_uchar_array(unsigned char *result, PyObject *input, int size);
void print_uchar_array(unsigned char *input, int size);
long double get_ld(double in);
void set_MJD_epoch(struct psrfits *pf, int imjd, int smjd, double offs);
void set_float_value(float *array,int index,float value);
