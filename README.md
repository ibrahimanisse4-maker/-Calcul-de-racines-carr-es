mode(0)

//CHAPITRE 1
//MATRICE DE VANDRMONDE
function [V]= Vander1(X,L)
    c=size(X,'c')
    V=zeros(L,c)
    for i =1:L
        V(i,:)=X.^(i-1)
    end
endfunction

//AUTRE METHODE
function V =Vander2(n,s,p)
    deff('Xn=f(n)','Xn=' +s)
    i=1:n
    X=f(i)
    V=zeros(p,n)
    for i=1:p
        V(i,:)=X.^(i-1)
    end
endfunction

// CHAPITRE 2 RESOLUTION DES EQUATIONS NON LINEAIRE
//1.1) METHODE DE LA BISSECTION OU DE DICHOTOMIE

function [x,i]=Dicho(a,b,s,epsi)
    deff('y=F(x)','y=' +s)
    i=0
    m=(a+b)/2
    while abs(a-b)/max(abs(a),abs(b))>epsi
        if F(m)*F(a)<0 then
            b=m
        elseif F(m)*F(a)>0
            a=m
        else F(m)=0
            a=b
        end
        m=(a+b)/2
        i=i+1
    end  
    x=m
endfunction

//1.2) METHODE DU POINT FIXE

function [x,i]=Pointfixe(x0,s,epsi)
    deff('y=g(x)','y=' +s)
    x1=g(x0)
    i=0
    while abs(x1-x0)/max(abs(x1),abs(x0))>epsi
        x0=x1
        x1=g(x0)
        i=i+1
    end
    x=x1
endfunction

// METHODE DE NEWTONE

function [x,k]=Newton(x0,s,epsi)
    deff('y=h(x)','y=' +s)
    k=0
    x1=x0-(h(x0)/numderivative(h,x0))
    while abs(x1-x0)/max(abs(x1),abs(x0))>epsi
        x0=x1
        x1=x0-(h(x0)/numderivative(h,x0))
        k=k+1
    end
    x=x1
endfunction

// CHAPITRE 3 RESOLUTION DES SYSTEMES LINEAIRES
// I) METHODE DIRECTE
//1) METHODE DE GAUSS
// premiere algo de GAUSS
function x = Gauss1(A,B)
    //1) Teste de tailles de A et B
   //recuperation des tailles de A et B
    [n m] = size(A)
    [p q] = size(B)
    // teste si la matrice A est bien caree
    if n~=m then
        error('erreur: la matrice A est non caree')
    end
     //teste si B est un vecteur colone
     if q~=1 then
         error('erreur: B n est pas un vecteur colone')
     end
     // teste si A et B ont meme nombre de ligne
     if p~=n then
     error('erreur : A et B n ont pas le meme nombre de ligne')     
     end
    //2) Echelonage de A
    // couple de B dans la n+1-eme colone de A
    A(:,m+1) = B
    // boucle pour les colones
    for j = 1:n-1
        //boucle pour les lignes
        for i = j+1:n
              // teste pour verifier que le pivot est non nul
            if abs(A(j,j)) < 1.d-16
                error('erreur: le pivot est nul')            
            end
             A(i,:) = A(i,:) - A(i,j)/A(j,j)*A(j,:)
         end
     end
     //3) remotee et calcul de la solution x
     x = zeros(n,1)
     // remontee par substitution
     // Rappel de la formule : xi =(bbi -sum(j=i+1^n)aij x j) / aii
     for i = 1:n
         A(i,:) = A(i,:)/A(i,i)
     end
// la formule devient
// xi = bi -sum(j=i+1^n) aij xj
//bi = A(i,n+1)
//Donc xi = A(i,n+1)-sum(j=i+1^n) aij xj
x(n) = A(n,n+1)
for i = n-1:-1:1
    x(i) = A(i,n+1)-sum(A(i,i+1:n).*x(i+1:n)')    
    end    
endfunction

//2) DECOMPOSITION LU =~ LDU
 // L : matrice triangulaire inferieur de diagonal 1
 // U : matrice triangulaire superieur
 //[L,U] = lu(A): une posibilite
 function [L,U] = DecompLU(A)
     n = size(A,'c')
     L(1,1) = A(1,1)
     for i=1:n
         L(i,1) = A(i,1)
         U(1,i) = A(1,i)/L(1,1)
         U(i,i) = 1
     end
     for i=2:n-1
         S = 0
         for k = 1:i-1
             S=S+L(i,k)*U(k,i)
         end
         L(i,i)=A(i,i)-S
         for j=1+i:n
             S=0
             for K=1:i-1
                 S=S+L(j,k)*U(k,i)
     end
     L(j,i)=A(j,i)-S
     S=0
     for k=1:i-1
         S=S+L(i,k)*U(k,j)
     end
     U(i,j)=(A(i,j)-S)/L(i,i)
 end
end
S=0
for k=1:n-1
    S=S+L(n,k)*U(k,n)
end
L(n,n)=A(n,n)-S
 endfunction
//3) METHODE DE CHOLESKY


// II) METHODES ITERATIVES
// 1) METHODE DE JACOBI (AX=B)
// A = D-E-F
// D : diag, E: triang inf, F: triang sup
A = [[6 2 3] ; [-1 7 5] ; [3 -2 6]];
B = [9; 8; 7];
function [solJ,iter,info] = jacobi(A,B,nmaxit,tol)
    // verification : aucun terme de la diagonale ne soit pas nul
    if~and(diag(A)) then
        error('erreur : presence d un zeros sur la diagonale de A')
    end
    // decomposition de A = D-E-F
    D = diag(diag(A))
    E = -triu(A)+D
    F = -tril(A)+D
    // initialisation
    solJ = B
    iter = 0
    info = 0
    for k = 1:nmaxit
        solJ = inv(D)*((E+F)*solJ + B)
        if max(abs(A*solJ - B)) < tol
            info = 1
            iter = k
            break
            end
    end
endfunction
[solJ,iter,info]=jacobi(A,B,100,0.01);
x=A\B ;// resolution directe

// 2) METHODE DE GAUSS SEIDEL
function [solG,iter,info] = GaussSeidel(A,B,nmaxit,tol)
    // verification : aucun terme de la diagonale ne soit pas nul
    if~and(diag(A)) then
        error('erreur : presence d un zeros sur la diagonale de A')
    end
    D = diag(diag(A))
    E = -triu(A)+D
    F = -tril(A)+D
     // initialisation
    solG = B
    iter = 0
    info = 0
    for k = 1:nmaxit
        solG = inv(D-E)*(B + F*solG)
        if max(abs(A*solG - B)) < tol then
            info = 1
            iter = k
            break
        end
    end
endfunction
[solG,iter,info]=GaussSeidel(A,B,100,0.01);

// 3) METHODE DE RELAXATION
function [solR,iter,info] = Relax(A,B,w,nmaxit,tol)
    // verification : aucun terme de la diagonale ne soit pas nul
    if~and(diag(A)) then
        error('erreur : presence d un zeros sur la diagonale de A')
    end
    // decomposition de A = D-E-F
    D = diag(diag(A))
    E = -triu(A)+D
    F = -tril(A)+D
     // initialisation
    solG = B
    iter = 0
    info = 0
    for k = 1:nmaxit
        solJ = inv(D)*((E+F)*solJ + B)
        solG = inv(D-E)*(B + F*solG)
        solR = (1 - w)*solJ + w*solG
           if max(abs(A*solR - B)) < tol then
            info = 1
            iter = k
            break
        end
    end
endfunction    
 [solR,iter,info] = Relax(A,B,2,100,0.01); 

// III) METHODES VARIATIONNELS
// 1) METHODE DE LA DESCENTE
// 2) METHODE DU GRADIENT A PAS FIXE
// 3) METHODE DU GRADIENT A PAS OPTIMAL

    
    
// CHAPITRE 3 : POLYNOME D INTERPOLATION
// 1.1) POLYNOME DE VENDERMOND
// matrice de vandermond
function [M] = Vand(U,m)
    n = length(U)
    M = zeros(n,m)
    for k = 1:m
        M(:,k) = U^(k-1)
    end
endfunction
// base canonique du polynome de vandermond
function [B] = basecan(n)
    x = poly([0],'x');
    B = zeros(1,n+1);
    for k =1:n+1
        B(k)=x^(k-1)
    end
endfunction
 [B] = basecan(3);
// [B] : La base cononique
// coef =[1,2,3,4,5,6,....] : Les coefficients
// B.*coef : Le produit des elements de la base et coef
// P = sum(B.*coef): Le polynome   
// 1.2) POLYNOME DE LAGRANGE
function [P]=Lagrange(X,Y)
    n=length(X);
    x=poly([0],'x');
    P=0;
    for i = 1:n
        L=1;
        for j = [1:i-1,i+1:n]
            L = L*(x-X(j))/(X(i)-X(j));
    end
end
    P = P+L*Y(i)
endfunction


// 1.3) POLYNOME DE NEWTONE
function [P]=Newtone(X,Y)
    n = length(X);
    for j =2:n
        for i =1:n-j+1
            Y(i,j) = (Y(i+1,j-1)-Y(i,j-1))/(X(i+j-1)-X(i))
    end
end
x=poly([0],'x')
P = Y(1,n)
for i =2:n
    P = P*(x-X(i)) + Y(i,n-i+1)
end
endfunction

// Probleme I
// 3) Fonction racine
function A=Racine1(s,a,b)
    deff('y=f(x)','y=' +s)
    A=fsolve([a,b],f)
endfunction

function R=Racine2(ke,ka,c)
    x=poly(0,'x')
    g = x^3 + ka*x^2 - (ke+ka*c)*x - ke*ka
    R=roots(g)
endfunction
//4) Fonction premier nbr positif
function [a] = Prempositif(A)
   a = 'echek'
    for i =1:length(A)
              if A(i)>0 then
                     a = A(i)
                     break;       
               end 
          end
endfunction
// Fonction PH
function [PH] = LEPH(c,ke,ka)
    ke=10^-14;ka=1.8*10^-5;
    R=Racine2(ke,ka,c)
    a = Prempositif(R)
    PH = -log10(a)
endfunction
// Fonction tracer courbe
function TracerPH()
    c = 10^-20:0.001:1
    cc =-log10(c)
    for i=1:length(cc)
        PH(i)=LEPH(c(i),10^-14,1.8*10^-5)
        z(i)=7
    end
    plot(cc,PH,cc,z)
endfunction
// PROBLEME 2
//1) Determinons le nombre de racine de f(x)=0
// De facon pratique
function [y]=f(x)
    y=sin((exp(-x))/(x + 2*10^-2))
endfunction
x=0:0.0001:0.02;
plot(x,f);
// De facon algorithmique
function [k]=NombreRacine(a,b,n)
    deff('y=f(x)','y =C')
    pas = 10^(-2*n)
    x = a:pas:b
    k = 0
    k1 = 0
    for i = 1:size(x,'c') -1
        if f(x(i))*f(x(i+1)) < 0 then
            k1 =k1 + 1
            end
    end
    while k1<>k
        k = k1
        pas = pas/4
        x = a:pas:b
        k1=0
        for i = 1:size(x,'c')-1
            if f(x(i))*f(x(i+1)) < 0 then
                k1 = k1 + 1
            end
         end   
     end
endfunction
function [p] = PetitRacine(a,b,n)
    pas = 10^(-2*n)
    x = a:pas:b
    K=NombreRacine(0,0.02,2)
    while K<>1
    for i = 1:size(x,'c') -1
        if f(x(i))*f(x(i+1)) < 0 then
            K=NombreRacine(a,b,n)
            pas= pas/2
            x = a:pas:b
            p=Dicho(x(i),x(i+1),'sin((exp(-x))/(x + 2*10^-n))',pas)
            end
        end
        end
endfunction

function [L,U] =Decompo(A)
     [l,c]=size(A)
     U(1,1:c) = A(1,1:c)
     L(1:l,1) = A(1:l,1)/A(1,1)
     for i =2:1:l
         U(i,j)=A(i,i)-L(i,1:i-l)*U(1:i-1,i)
         for j=i+1:1:c
             S=0
             T=0
             for k =1:1:i-1
                 U(i,j)=A(i,j)-S
                 L(i,j)=A(j,i)-T
                 S=S+L(j,k)*U(k,j)
                 T=T+L(j,k)*U(k,i)/U(i,i)
             end
         end
     end
endfunction

function [A,b]=matrice(n)
    A=zeros(n,n)
    for i=1:n
        A(i,i)=4
        if(i<n) then
            A(i,i+1)=-1
            A(i+1,i)=-1
        end
        b(i)=modulo(i,2)
    end
endfunction
