%Gillis model
%Distribution of the number of visits at the origin
%Mittag-Leffler distribution

tic
clear
clc
close all
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesFontSize',11)

ep=0.25;  %epsilon
T=1e3;  %time of each trajectory
N=1e5;  %number of trajectories  
Counts=zeros(1,T+1);    %tmp vector for the number of visits
Init=0; %you can change the starting point
Fin=0;  %you can change the final point and count the number of times
        %the walker arrives there

parfor n=1:N
    %initial condition
    x=Init;
    if Init==Fin
        c=1;
    else
        c=0;
    end
    %Del is the deviation DELTA from the simple symmetric case
    Counts_1=zeros(1,T+1);
    %evolves the trajectory
    for i=1:T
        r=rand;
        if x==0
            Del=0;
        else
            Del=ep/x;
        end
        if r<=(0.5*(1+Del))
            v=-1;
        else
            v=1;
        end
        x=x+v;
        if x==Fin
            c=c+1;
        end    
    end
    Counts_1(c)=Counts_1(c)+1;
    Counts=Counts+Counts_1;
end

b=0.5+ep; %rho
t=1:T+1; %vector of the counts (1,2,3,4,...)
F=Counts(Counts~=0)/sum(Counts);
t=t(Counts~=0);

if Init==0 && Fin==0
    %Non-ergodic case
    if ep < 0.5 && ep > -0.5  
        %Darling Kac style
        n_mean=dot(t,F)*gamma(1+b);
        c_ep=2^(0.5-ep)*gamma(1+ep)/gamma(1-ep)*gamma(0.5-ep)/gamma(0.5+ep);
        n_mean_th=(T)^b/(c_ep);
        xi=t/n_mean;
        %The following line just evaluates ratio between th mean and sim
        n_mean_ratio=n_mean/n_mean_th;
        v=(1./xi).^(1/b);
        pdf2=levy_dens(b,v);
        z=1/(b)*v.^(b+1).*pdf2;
        
        figure(1)
        plot(xi,F*n_mean,'.b');
        hold on
        plot(xi,z,'-k');
        xlabel('\xi','Fontsize',15);
        ylabel('$P(\xi)$','Fontsize',15,'Interpreter','latex');
        figure(2)
        semilogy(xi,F*n_mean,'.b');
        hold on
        semilogy(xi,z,'-k');
        xlabel('\xi','Fontsize',15);
        ylabel('$\log P(\xi)$','Fontsize',15,'Interpreter','latex');
    end
    
    %Limiting case (exponential)
    if ep == -0.5
        n_mean=dot(t,F);
        xi=t/n_mean;
        n_mean_th=0.25*log(T);
        %The following line just evaluates ratio between th mean and sim
        n_mean_ratio=n_mean/n_mean_th;
        figure(1)
        plot(xi,F*n_mean,'.b');
        hold on
        plot(xi,exp(-xi),'-k');
        xlabel('\xi','Fontsize',15);
        ylabel('$P(\xi)$','Fontsize',15,'Interpreter','latex');
        figure(2)
        semilogy(xi,F*n_mean,'.b');
        hold on
        semilogy(xi,exp(-xi),'-k');
        xlabel('\xi','Fontsize',15);
        ylabel('$\log P(\xi)$','Fontsize',15,'Interpreter','latex')
    end
    
    %Ergodic case
    if ep >=0.5
        n_mean=dot(t,F);
        n_mean_th=(T)/(2*ep/(2*ep-1));
        xi=t/n_mean;
        n_mean_ratio=n_mean/n_mean_th;  %needed just to
        %                                    evaluate the ratio between th and sim
        figure(1)
        plot(xi,F*n_mean,'.b');
        hold on
        xlabel('\xi','Fontsize',15);
        ylabel('$P(\xi)$','Fontsize',15,'Interpreter','latex');
        figure(2)
        semilogy(xi,F*n_mean,'.b');
        xlabel('\xi','Fontsize',15);
        ylabel('$\log P(\xi)$','Fontsize',15,'Interpreter','latex');
    end
    
end

%T-dependent expression
%plots everything
figure(3)
plot(t,F,'.b');
xlabel('$n$','Interpreter','latex','Fontsize',15);

toc