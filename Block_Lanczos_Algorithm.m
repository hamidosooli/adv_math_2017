%The Block Lanczos Algorithm for Computing 'r' Largest Eigenvalues
%Programmed by Hamid Osooli 9602644
%Based on the Section 10.3.7 of the Book "Matrix Computations", G. H. Galoup, C. H. Van Loan,
%4'th edition, p.p. 569
clc, clear all
%% Create a Random Symmetric Matrix
dim=200;%Random Symmetric Matrix Dimension
for i=1:1:dim
    for j=1:1:i
        A(i,j)=rand;
        A(j,i)=A(i,j);
    end
end
r = input('How many eigenvalues you are looking for(less than 200)'); %Number of eigen values we are looking for
%% 1'st Step
R(:,1)=rand(dim,1);
B(1)=sqrt(transpose(R(:,1))*R(:,1));
X(:,2)=R(:,1)/B(1);
M(2)=transpose(X(:,2))*A*X(:,2);
for k=2:1:r
    R(:,k)=(A*X(:,k))-(X(:,k)*M(k))-(X(:,k-1)*B(k-1));
    B(k)=sqrt(transpose(R(:,k))*R(:,k));
    X(:,k+1)=R(:,k)/B(k);
    M(k+1)=transpose(X(:,k+1))*A*X(:,k+1);
end
%% 2'nd Step
for k=1:1:r
    Q(:,k) = X(:,k+1);%Eliminating X first column
end
T=transpose(Q)*A*Q;%Checking the Tridiagonal Truncation Matrix