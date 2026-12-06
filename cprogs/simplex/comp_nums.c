/*
 *  comp_nums.c
 *  SimplexMethod
 *
 *
 */

#include "stdlib.h"
#include "comp_nums.h"

int comp_nums(const int *n1, const int *n2)
{
	if (*n1 <  *n2) return -1;
	if (*n1 == *n2) return 0;
	if (*n1 >  *n2) return 1;
}
