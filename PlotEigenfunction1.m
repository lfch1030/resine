function PlotEigenfunction1(uu,mesh,n4N,i,j)
% n4N es el número de eigenvectores por vecindad gruesa
% i es el i-ésimo eigenvector a graficar.
% j, es la j-ésima vecindad gruesa, de izq a der, de abajo hacia arriba.
    NumberOfVertices = size(mesh.V,1); 
    uh=uu(1:NumberOfVertices,i+(j-1)*n4N);
    figure
    for ie=1:size(mesh.P,1)
        hold on;
        qq=mesh.P(ie,1);
        index=(mesh.P(ie,2:qq+1))';
        uu_tmp=[uh(index);uh(index(1))];  % FIRST COMPONENT
        % uu_tmp=[uh2(index);uh2(index(1))];  % SECOND COMPONENT
        vert_temp=[mesh.V(index,:); mesh.V(index(1),:)];
        fill3(vert_temp(:,1),vert_temp(:,2),uu_tmp,uu_tmp);
    end
    %shading flat
    view(3)
    grid on
    colorbar
end
