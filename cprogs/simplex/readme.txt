A SIMPLE IMPLEMENTATION OF THE SIMPLEX METHOD IN C

by Andrew Sills, 2005.
*******************************************************

This program is a naive implementation of the revised simplex
method in C.

It works only on problems of the form


max c  x  + c  x   + . . . + c    x
     0  0    1   1            n-1  n-1
	 
	 
subject to

 a    x    + a   x  + . . . +  a      x     <  b
   00   0     01  1             0,n-1  n-1  =   0
   
 a    x    + a   x  + . . . +  a      x     <  b
   10   0     11  1             1,n-1  n-1  =   1
   
        . . .

 a        x    +  . . . + a         x       <  b
   m-1,0   0                m-1,n-1  n-1    =   m-1

    x   ,  x  , . . . , x     >  0
     0      1            n-1  =
	 
where b  >  0  for all i = 0, 1, ... , m-1 .
       i =

In other words, it does NOT implement the two-phase simplex
method.

Download the source files into a common directory.

From the UNIX prompt enter the command

gcc -o simplex main.c

to compile the code and name the executable "simplex".

Assuming the entries of the 'A' matrix stored in a file called 'a1'
(with each datum separated by a return character), the 
entries of the requirement vector b are stored in a file called
'b1', the entries of the objective function vector c are
stored in a file called 'c1', and the A matrix has, say, 3 rows
and 4 columns, then entering

./simplex 3 4 a1 b1 c1

from the unix prompt should execute the program.

This implementation is intended more for pedagogical than for
practical use.  Lots of intermediate output is piped to the 
screen to demonstrate what calculations are being done as
the simplex method executes.  Also note that all variables
and matrices are labeled starting at 0 rather than 1 in keeping
with standard C usage.

*****************************************************************
