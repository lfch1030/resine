function [Sl,Ml,LagrangeH1Local,fl]=LocalMatrices(X)
NumberOfSides=size(X,1);
[area_components,centroid]=baric(X);
Xs=X-ones(NumberOfSides,1)*centroid;
verts=X;
dimP1 = 3; % Method has 1 degree of freedom per vertex
%__________________________________________________________________________
%    Local MASS matrix ---
[mQ]=intP(4,X);   % compute quadrature nodes and weights on the polygon
nQ=mQ(:,1:2);     % quadrature nodes
wQ=mQ(:,3);       % quadrature weights
nw=size(mQ,1);    % # quadrature nodes
nQs=nQ-ones(nw,1)*centroid;    % shift quadrature nodes
p_nQs=[ones(nw,1),nQs];%   evaluate polynomials on nQs
%
ldl  =zeros(1,dimP1);
Gm   =zeros(dimP1,dimP1);
mx_mx=zeros(dimP1,dimP1);
my_my=zeros(dimP1,dimP1);
mx_my=zeros(dimP1,dimP1);
my_mx=zeros(dimP1,dimP1);            
p_nQs_x= [zeros(nw,1),ones(nw,1) ,zeros(nw,1)];% evaluate partial_x  polynomials on nQs
p_nQs_y= [zeros(nw,1),zeros(nw,1), ones(nw,1)];% evaluate partial_y  polynomials on nQs     
for l=1:nw
    [EtaG_11,EtaG_12,EtaG_21,EtaG_22]=Eta(nQ(l,:));% Evaluating the tensor EtaG (this is the tensor  multiplying to the Gradient of u) on nQ
    for j=1:dimP1
        for i=1:dimP1
            Gm(i,j)     =Gm(i,j)      + wQ(l)*p_nQs(l,i)   *p_nQs(l,j)   *g_data(nQ(l,:));
            mx_mx(i,j)  =mx_mx(i,j)   + wQ(l)*p_nQs_x(l,i) *p_nQs_x(l,j) *EtaG_11;
            mx_my(i,j)  =mx_my(i,j)   + wQ(l)*p_nQs_x(l,i) *p_nQs_y(l,j) *EtaG_12;
            my_mx(i,j)  =my_mx(i,j)   + wQ(l)*p_nQs_y(l,i) *p_nQs_x(l,j) *EtaG_21;
            my_my(i,j)  =my_my(i,j)   + wQ(l)*p_nQs_y(l,i) *p_nQs_y(l,j) *EtaG_22;         
        end
        ldl(j)=ldl(j)+wQ(l)*loadcal(nQ(l,:))*p_nQs(l,j); %calcula la proyeccion  L^2 de f sobre los polinomios de grado <=2
    end
end
IntEtaGradP1GradP1= mx_mx + mx_my + my_mx + my_my;
%__________________________________________________________________________
%    Local STIFFNESS matrix ---
linear_polynomials = {[0,0], [1,0], [0,1]}; % Impose an ordering on the linear polynomials
mod_wrap = @(x, a) mod(x-1, a) + 1; % A utility function for wrapping around a vector
D = zeros(NumberOfSides, dimP1); D(:, 1) = 1;
B = zeros(dimP1, NumberOfSides); B(1, :) = 1/NumberOfSides;
for vertex_id = 1:NumberOfSides
	prev = verts(mod_wrap(vertex_id - 1, NumberOfSides), :);
	next = verts(mod_wrap(vertex_id + 1, NumberOfSides), :);
	vertex_normal = [next(2) - prev(2), prev(1) - next(1)]; % Average of normals on edges
    for poly_id = 2:dimP1 % Only need to loop over non-constant polynomials
        poly_degree = linear_polynomials{poly_id};
		monomial_grad = poly_degree;%/ diameter; % Gradient of a linear polynomial is constant
        D(vertex_id, poly_id)=Xs(vertex_id, poly_id-1);
		B(poly_id, vertex_id) = 0.5 * dot(monomial_grad, vertex_normal);
    end
end
projector = (B*D) \ B; % Compute the local Ritz projector to polynomials   % like PNs = inv(G)*B;  PiNabla star projector (polynomial basis) 
stabilising_term = (eye(NumberOfSides) - D * projector)' * (eye(NumberOfSides) - D * projector);
G = B*D; G(1, :) = 0;
sigma= 1; %trace(projector' * G * projector)/2;
local_stiffness  = projector' * G * projector + sigma*stabilising_term;
local_stiffness2 = projector' * IntEtaGradP1GradP1 * projector + sigma*stabilising_term;
%__________________________________________________________________________
Sl=local_stiffness2;
Ml = projector' * Gm * projector;
LagrangeH1Local=[Gm(1,1:3)*projector]';  %%% para imponer la int zero 0  del sigma
fl=[ldl*projector]';  
end