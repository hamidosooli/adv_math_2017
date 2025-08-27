%The Crout Method for Solving Sets of Linear Algebraic Equations
%Programmed by Hamid Osooli 9602644
%Based on the Apendix of the Book "Methods of Applied Mathematics", Francis B. Hildebrand
clc, clear all

A = input('Please enter Matrix A');     %get coefficient matrix
C = input('Please enter Matrix C');     %get column vector

M = [A,C];      %combine A and C in M
%dim1 = size(M);
%check = zeros(dim1(1),1);
%for m=1:1:dim1(1)
    %for n=1:1:dim1(2)
        %check(m,1) = check(m,1) + M(m,n);
    %end
%end
%M = [A,C,check];
%M = [A,C];
dim = size(M);  %get M dimension
%%
%1'st Step
M_prime = zeros(dim);   %predefine auxiliary matrix
%%
%2'nd Step
M_prime(1,:) = M(1,:)/M(1,1);   %the first row of M' is the first row of M divided by its leading element
M_prime(:,1) = M(:,1);          %the first column of M' is identical with the first column of M
%%
%3'rd Step
for i=2:1:dim(1)
    for j=2:1:dim(2)
        if j<=i
        sigma = 0;
        for k=1:1:j-1
            sigma = sigma + (M_prime(i,k)*M_prime(k,j));
        end
        M_prime(i,j) = M(i,j) - sigma;  %for the elements on or below the principal diagonal of M' do this (pp.351,eq.4)
        end
%%
%4'th Step
if j>i
        sigma = 0;
        for k=1:1:i-1
            sigma = sigma + (M_prime(i,k)*M_prime(k,j));
        end
        M_prime(i,j) = (M(i,j) - sigma)/M_prime(i,i);   %for each element to the right of the principal diagonal of M' do this (pp.351,eq.5)
end
    end
end
%%
%1'st Step
for z=1:1:dim(1)
    A_prime(:,z) = M_prime(:,z);
end
C_prime = M_prime(:,dim(2)); 
%X_check = zeros(dim(1),1);
X = zeros(dim(1),1);
%%
%2'nd Step
%X_check(dim(1)) = C_prime(dim(1));
X(dim(1)) = C_prime(dim(1));    %the last element of X is identical with the last element of C'
%%
%3'rd Step
for i=dim-1:-1:1    %the elements of X are determined in the reverse order(pp.341)
    sigma = 0;
    for k=i+1:1:dim(1)
        %sigma = sigma + (A_prime(i,k)*X_check(k));
        sigma = sigma + (A_prime(i,k)*X(k));
    end
    %X_check(i) = C_prime(i) - sigma;
    X(i) = C_prime(i) - sigma;  %X determination (pp.341, eq.6)
end
%X = X_check - 1;