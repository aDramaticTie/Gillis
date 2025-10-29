%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Occupation time of the positive axis for the Gillis CTRW
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
clear
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesFontSize',11);

%Choose the distribution
alpha=0.8;  %must be less than 1
ep=0.9;
t0=1;   %cut-off for the waiting time distribution
T=1e8;  %n of steps of each trajectory
Tmax=1e7;    %we have to fix a maximum physical time, so that all walks
              %will last the same amount of time
N=1e7;  %number of trajectories (if N=1e5 the program ends after 382s, with the mac at the university)
S=zeros(1,N); %here I want to save, for each trajectory, how many steps

Lt=0;   %local time (occupation of the posAxis);
Tt=0;   %total time;

Q=zeros(1,N);   %here I save the local time for each walk
parfor n=1:N
    x=0;    %Initial condition
    %waiting time       
    %you can not use the same random number both for direction and waiting time
    tmp=t0/(1-rand)^(1/alpha); 
    
    Tt=tmp;
    Lt=tmp;
    
    %Check if the first waiting time exceeded Tmax...
    if tmp>=Tmax
            Tt=Tmax;
            Lt=0;
            S(n)=0;
    %...if not, evolve the trajectory
    else
        x=x+sign(rand-0.5);
        for i=2:T
            %waiting time       
            %%you can not use the same random number for both direction and waiting time
            tmp=t0/(1-rand)^(1/alpha);
            %Check if last step was or not in the set x>0
            if x>0
                Contr=1;
            else
                Contr=0;
            end
            if Tt+tmp>Tmax
                tmp=Tmax-Tt;
            end
            Tt=Tt+tmp;
            if x==0 && Contr==1 %N.B: nel CTRW questo check non cambia
                Lt=Lt+tmp;      %un cazzo
            end
            if x>0
                Lt=Lt+tmp;
            end
            if Tt>=Tmax
                S(n)=i;
                break
            end
            if abs(x)>0
                x=x+sign(rand-0.5*(1+ep/x));
            else
                x=x+sign(rand-0.5);
            end
        end
    end
    Q(n)=Lt/Tmax;
end
bins=75;
D_bin=1/bins;
[R,t]=hist(Q,bins);
R_scaled=R/sum(R)/D_bin;
figure(2)
z=asin(2*t-1);
semilogy(z,R_scaled,'sb','MarkerSize',5);
xlabel('$\arcsin(2u-1)$','Interpreter','latex','Fontsize',15);
ylabel('$P(u)$','Interpreter','latex','Fontsize',15);
hold on
%Parameters for the Lamperti distribution
rho=alpha*(0.5+ep);
if ep>0.5
    rho=alpha;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Note on the symmetry parameter: in the non-ergodic case
%the expected occupation time of the positive axis is just
%0.5, hence a=1. In the ergodic case instead the expected
%occupation must be computed from the stationary distribution:
%since the stationary probability of occupying the origin
%is 2ep-1/2ep and the process is symmetric, it follows
%that the positive and the negative axis share 1/4ep of
%occupation probability. This means a=4ep-1.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
a=1;
if ep>0.5
    a=4*ep-1;
end
Nrm=a*sin(pi*rho)/pi;
sample=(0:0.001:1);
num=Nrm*sample.^(rho-1).*(1-sample).^(rho-1);
den=a^2*sample.^(2*rho)+2*a*cos(pi*rho)*sample.^rho.*(1-sample).^rho+(1-sample).^(2*rho);
semilogy(asin(2*sample-1),num./den,'r-','LineWidth',2);

figure(1)
semilogy(t,R_scaled,'sb','MarkerSize',5);
xlabel('$u$','Interpreter','latex','Fontsize',15);
ylabel('$P(u)$','Interpreter','latex','Fontsize',15);
hold on
semilogy(sample,num./den,'r-','LineWidth',2);

filename=['Gillis_CTRW_Nt=1e',num2str(log10(N)),'_Tmax=1e',...
    num2str(log10(Tmax)),'_T=1e',num2str(log10(T)),'_eps=',num2str(ep),'_alpha=',num2str(alpha),'_posAxis'];
save(filename);

toc