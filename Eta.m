function [Eta_11,Eta_12,Eta_21,Eta_22]=Eta(v);
%
%  Input :  vértice v=(x,y)
%  Output:  Evaluación de las entradas Eta_{ij} en el vértice v
%           Los Eta_{ij} pueden ser variables 

x=v(1);
y=v(2);

Eta_11=1;   % 1-alpha*y;
Eta_12=0;
Eta_21=0;
Eta_22=1;


end
