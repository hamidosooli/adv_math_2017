%The Gauss-Jordan Reduction Method for Solving Sets of Linear Algebraic Equations
%Programmed by Hamid Osooli 9602644
%Based on the Chapter 1.2. of the Book "Methods of Applied Mathematics", Francis B. Hildebrand
clc, clear all

A = input('Please enter Matrix A');     %get coefficient matrix
C = input('Please enter Matrix C');     %get column vector

M = [A,C];      %combine A and C in M
dim = size(M);  %get M dimension
j = 1 ;
for i=1:1:dim(1)                                    %Go to the next row
    if M(i,j)~=0                                    %If this coefficient is non-zero
        M(i,:) = M(i,:) / M(i,j);                   %Devide this row by it
        for m=1:1:dim(1)                            %for all rows
            if m~=i                                 %except the one which division was done
                M(m,:) = M(m,:) - (M(m,j)*M(i,:));  %do the elimination 
            end
        end
        j = j+1;                                    %look for the next variable
    end
end