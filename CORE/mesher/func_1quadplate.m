function [nodeID,node,EL,RS]=func_1quadplate();

nodeID=[1 3 
        2 4]
      
EL=[1 2 3 4]


b=10

node=[ 3  3  0
      12  0  b
       9  6  -b
       6 10  0];

RS=[
1 0 0 0 0 0 0
2 0 0 0 0 0 0
3 0 0 0 0 0 0
4 0 0 0 0 0 0]