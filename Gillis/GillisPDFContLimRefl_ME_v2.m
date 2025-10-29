%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Gillis PDF continuum limit by not rescaling
%Uniform solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
clear
clc
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesFontSize',11);

%Initial parameters
ep=-0.25;
T=1e4;  %n of steps
P=zeros(T+1,T+1);
P(1,1)=1;

%Find a
f=@(s) abs(s)*gamma(abs(s)-ep)/gamma(abs(s)+1+ep)-gamma(1-ep)/gamma(1+ep);
s0=1;
a=fzero(f,s0);

for i=1:T
    P(i+1,1)=0.5*(1+ep)*P(i,2);
    P(i+1,2)=P(i,1)+0.5*(1+ep/2)*P(i,3);
    for j=2:T-1
        P(i+1,j+1)=0.5*(1-ep/(j-1))*P(i,j)+0.5*(1+ep/(j+1))*P(i,j+2);
    end
end
P(T+1,T+1)=0.5*(1-ep/(T-1))*P(T,T);

p=P(T+1,1:2:end);
%The following 2 lines are needed to return to the whole space case
p=0.5*p;
p(1)=2*p(1);
x=(0:2:200);
xx=linspace(0,max(x),10000);
y=xx;
yy=y;
u=y;

%In the following I will use exp(gammaln(x)) to obtain gamma(x), because
%for very large x MATLAB cannot compute gamma(x). gammaln(x) does not
%require the function gamma(x)
if ep<0.5
    for i=1:length(xx)
        if xx(i)<a
            y(i)=2^(ep-1/2)/gamma(0.5-ep)*gamma(1-ep)/gamma(1+ep)*...
                exp(-xx(i)^2/(2*T));
            u(i)=2^(ep-1/2)/gamma(0.5-ep)*gamma(1-ep)/gamma(1+ep);
        else
        y(i)=2^(ep-1/2)/gamma(0.5-ep)*xx(i)*...
            exp(gammaln(xx(i)-ep)-gammaln(xx(i)+1+ep))*exp(-xx(i)^2/(2*T));
        u(i)=2^(ep-1/2)/gamma(0.5-ep)*xx(i)*...
            exp(gammaln(xx(i)-ep)-gammaln(xx(i)+1+ep));
        end
    end    
else
    for i=1:length(xx)
        if xx(i)<a
            y(i)=(2*ep-1)/(2*ep)*gammainc(0.5*xx(i)^2/(T),0.5+ep,'upper')/...
                gamma(0.5+ep);
            u(i)=(2*ep-1)/(2*ep);
        else 
            y(i)=(2*ep-1)/(2*ep)*gamma(1+ep)/gamma(1-ep)*...
                xx(i)*exp(gammaln(xx(i)-ep)-gammaln(xx(i)+1+ep))*...
                (gammainc(0.5*xx(i)^2/(T),0.5+ep,'upper'))/gamma(0.5+ep);
            u(i)=(2*ep-1)/(2*ep)*gamma(1+ep)/gamma(1-ep)*...
                xx(i)*exp(gammaln(xx(i)-ep)-gammaln(xx(i)+1+ep));
        end    
    end
end


figure(1)
str='sb';
if ep<0.5
    loglog(x,(T)^(0.5-ep)*p(1:numel(x))/2,str,'Markersize',5);
    ylabel('$t^{1/2-\epsilon}p(x,t)$','Interpreter','latex','Fontsize',15);
    hold on;
else
    loglog(x,p(1:numel(x))/2,str,'Markersize',5);
    ylabel('$p(x,t)$','Interpreter','latex','Fontsize',15);
    hold on;
end
loglog(xx,y,'--b','Linewidth',2);
loglog(xx,u,'-r','Linewidth',2);
xlabel('$x$','Interpreter','latex','Fontsize',15);    

figure(2)
if ep<0.5
    semilogy(x,T^(0.5-ep)*p(1:numel(x))/2,str,'Markersize',5);
    ylabel('$t^{1/2-\epsilon}p(x,t)$','Interpreter','latex','Fontsize',15);
    hold on;
else
    semilogy(x,p(1:numel(x))/2,str,'Markersize',5);
    ylabel('$p(x,t)$','Interpreter','latex','Fontsize',15);
    hold on;
end
semilogy(xx,y,'--b','Linewidth',2);
semilogy(xx,u,'-r','Linewidth',2);
xlabel('$x$','Interpreter','latex','Fontsize',15);


toc