function [h,u,mu,rho,av,nu,den_loc,lines] = Output_reader_09_07_2025(time)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lines = readlines("para.txt");

myString = lines(14);
den_loc = (str2num(regexp(myString,'\d?\.?\d+','match')))/2;

%%%%%%%%%%%%%%%%%%%%%%%%%
str = sprintf ("avg%5.4f.txt",time);
%str = "test0.0000.txt";
fid = fopen(str,'rt');   % Name of the output text file should be given here
datacell = textscan(fid, '%f%f%f%f%f','headerLines', 1);
fclose(fid);


%#1:h 2:mean_u 3:mean_mu 4:mean_rho 5:mean_av 

h     =  datacell{1};
u     =  datacell{2};
mu     =  datacell{3};
rho     =  datacell{4};
av   =  datacell{5};

nu = mu./rho;



