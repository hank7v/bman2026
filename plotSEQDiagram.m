syms GxFig FxFig bxFig qxFig

m=1;
n=1;

GxFig=G;
FxFig=Fp;

% replacing indefined intervals with the true ones
syms ett
ett(1)=0;
for i=2:NI+1;
    ett(i)=ett(i-1)+dt(i-1);
end

for i=1:NI+1
    GxFig=subs(GxFig,tt(i),ett(i));
    FxFig=subs(FxFig,tt(i),ett(i));
end


figure('Units','normal','Position',[.02 .55 .35 .40])
for m=1:3
    subplot(3,1,m)
    hold on
    plot(eval(ett(1)):10:eval(ett(NI+1)),zeros(1,eval(ett(NI+1)/10+1)),'k')
    for i=1:NI
        tvals = 0:10:eval(ett(i+1))-eval(ett(i));
        expr = GxFig(i,m);
        remaining = symvar(expr);
        remaining = remaining(~arrayfun(@(v) strcmp(char(v),'tp'), remaining));
        for si=1:length(remaining)
            vname = char(remaining(si));
            if exist(vname,'var')
                expr = subs(expr, remaining(si), eval(vname));
            end
        end
        f = matlabFunction(expr, 'Vars', tp);
        plot(eval(ett(i)):10:eval(ett(i+1)), f(tvals))
        pause(0.1)
    end
end

figure('Units','normal','Position',[.40 .55 .35 .40])
myt=eval(ett(1)):10:eval(ett(NI+1));
myq=zeros(3,length(myt));
for m=1:3
    subplot(3,1,m)
    hold on
%     figure
%     hold on
    plot(eval(ett(1)):10:eval(ett(NI+1)),zeros(1,eval(ett(NI+1)/10+1)),'k')
    f0=0;
    %myt=eval(ett(1)):10:eval(ett(NI+1));
    %myq=zeros(1,length(myt));
    startingIndex=1;
    for i=1:NI
        if i==1
            %qxFig=L*(Fp(1,m),tp,tt(i),tp);
            % the only time is tt(1)=tt1, and it is replaced by ett(1)=0.
            % bcFif at this moment is only function of tp
            qxFig=L*subs(Fp(1,m),tt(i),ett(i));
            f=symfun(eval(qxFig),tp);
            % we create the full trajectory vector. 
        else
            %qxFig=s(i)*s(i-1)*f0+L*int(Fp(i,m),tp,tt(i),tp);
            % replacing tt1, tt2, ... times with true (still symbollic) values
            % from the sequence diagram table
            for j=1:i
                qxFig=s(i)*s(i-1)*f0+L*subs(Fp(i,m),tt(j),ett(j));
            end
            f=symfun(eval(qxFig),tp);
        end
        plot(eval(ett(i)):10:eval(ett(i+1)),f(eval(ett(i)):10:eval(ett(i+1))))
        pause(0.1)
        f0=f(eval(ett(i+1)));
        
        endingIndex=startingIndex-1+length(eval(ett(i)):10:eval(ett(i+1)));
        myq(m,startingIndex:endingIndex)=f(eval(ett(i)):10:eval(ett(i+1)));
        startingIndex=endingIndex;
    end
end

%{
    figure('Units','normal','Position',[.2 .1 .75 .85])
myqd=sqrt(diff(myq,2).^2);
myq_COLOR=myqd/max(myqd);
for i=1:length(myq)
  plot3(myq(1,i),myq(2,i),myq(3,i),'color',[1-myq_COLOR(1,i) myq_COLOR(1,i) 0],'Marker','o')
  hold on;
  pause(0.01);
end

figure('Units','normal','Position',[.2 .1 .75 .85])
plot3(myq(1,i),myq(2,i),myq(3,i))
%}


figure('Units','normal','Position',[.02 .05 .75 .45])
for m=1:3
    for n=1:3
        subplot(3,3,(m-1)*3+n)
        hold on
        plot(eval(ett(1)):10:eval(ett(NI+1)),zeros(1,eval(ett(NI+1)/10+1)),'k')
        myt=eval(ett(1)):10:eval(ett(NI+1));
        myb=zeros(1,length(myt));
        startingIndex=1;
        % the outer integral in dtprime
        for i=1:NI
            if i==1
                % contribution from for the first interval contains only
                % the indefined Fp, as there are not previous intervals
                % computed
                bxFig=L^2*int(Fp(1,m)*Fp(1,n),tp,tt(i),tp);
                % the only time is tt(1)=tt1, and it is replaced by ett(1)=0.
                % bcFif at this moment is only function of tp
                bxFig=subs(bxFig,tt(i),ett(i));
                % the functionduring the first interval with numerical values
                % replacing the symbolic ones
                f=symfun(eval(bxFig),tp);
                % plotting it
                plot(eval(ett(i)):10:eval(ett(i+1)),f(0:10:eval(ett(i+1))-eval(ett(i))))
                pause(0.1)
                endingIndex=startingIndex-1+length(eval(ett(i)):10:eval(ett(i+1)));
                myb(startingIndex:endingIndex)=f(0:10:eval(ett(i+1))-eval(ett(i)));
                startingIndex=endingIndex;
                % the  function numerical value at the starting point of the new interval
                f0=f(eval(ett(i+1)));
            else
                % contribution from the other intervals
                FF(m)=0;
                FF(n)=0;
                % the sum of terms in the inner intergals in dt''
                % for 1,2,...,i-1 we have defined integrals F
                for j=1:i-1
                    FF(m)=FF(m)+F(j,m)*s(j);
                    % only if n~=m we have to compute also the other term
                    FF(n)=FF(n)+(n~=m)*F(j,n)*s(j);
                end
                % and for j=i we have the contribution of the undefined
                % interval Fp
                FF(m)=FF(m)+Fp(i,m)*s(i);
                FF(n)=FF(n)+(n~=m)*Fp(i,n)*s(i);
                % the analytical function in the i-th interval
                bxFig=f0+L^2*int(FF(m)*FF(n),tp,tt(i),tp);
                % replacing tt1, tt2, ... times with true (still symbollic) values
                % from the sequence diagram table
                for j=1:i
                    bxFig=subs(bxFig,tt(j),ett(j));
                end
                % replacing symbolic values with numbers.
                f=symfun(eval(bxFig),tp);
                % plotting it
                plot(eval(ett(i)):10:eval(ett(i+1)),f(eval(ett(i)):10:eval(ett(i+1))))
                pause(0.1)
                endingIndex=startingIndex-1+length(eval(ett(i)):10:eval(ett(i+1)));
                myb(startingIndex:endingIndex)=f(eval(ett(i)):10:eval(ett(i+1)));
                startingIndex=endingIndex;
                % numerical value at the starting point of next iterval
                f0=f(eval(ett(i+1)));
            end
        end
    end
end

%         disp(['b(' num2str(m) ',' num2str(n) ') computed by tti i=1,....n-steps: ' char(simplify(b(m,n)))]);
%         pause(1);


