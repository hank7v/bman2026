set(0,'DefaultFigureUnits','normal');
syms GxFig FxFig bxFig qxFig

m=1;
n=1;

GxFig=G;
FxFig=Fp;

% replacing undefined intervals with the true ones
syms ett
ett(1)=0;
for i=2:NI+1;
    ett(i)=ett(i-1)+dt(i-1);
end

for i=1:NI+1
    GxFig=subs(GxFig,tt(i),ett(i));
    FxFig=subs(FxFig,tt(i),ett(i));
end

% collect all symbolic variables from b and ett, read values from PARAMETER WINDOW GUI
all_syms = symvar([ett(:); b(:)]);
all_syms = all_syms(~arrayfun(@(v) strcmp(char(v),'tp'), all_syms)); % exclude tp
all_vals = zeros(1, length(all_syms));
for si = 1:length(all_syms)
    vname = char(all_syms(si));
    % first try to match against PARAMETER WINDOW GUI fields (authoritative source)
    matched = false;
    for pi = 1:NBSYMS
        if strcmp(get(BSYMSL{pi},'string'), vname)
            all_vals(si) = str2double(get(BSYMS{pi},'string'));
            matched = true;
            break;
        end
    end
    % fallback to workspace if not found in GUI
    if ~matched && evalin('caller', ['exist(''' vname ''',''var'')'])
        all_vals(si) = evalin('caller', vname);
    end
end

ett_num = double(subs(ett, all_syms, all_vals));

% helper: substitute all known numeric vars, then evaluate over tvals
numeval = @(expr, tvals) double(subs(subs(expr, all_syms, all_vals), tp, tvals));

% pre-substitute all numeric values into Fp and F so no symbolic vars remain
% first replace tt(i) time symbols with numeric ett_num values, then sequence params
FpNum = Fp;
FNum  = F;
for i=1:NI+1
    FpNum = subs(FpNum, tt(i), ett_num(i));
    if i <= NI
        FNum = subs(FNum, tt(i), ett_num(i));
    end
end
FpNum = subs(FpNum, all_syms, all_vals);
FNum  = subs(FNum,  all_syms, all_vals);

% --- Figure 1: Gradient waveforms ---
figure('Units','normal','Position',[.05 .1 .6 .8])
for m=1:3
    subplot(3,1,m)
    hold on
    t_start = ett_num(1);
    t_end   = ett_num(NI+1);
    tbase = t_start:10:t_end; plot(tbase, zeros(1,length(tbase)), 'k')
    for i=1:NI
        tvals = ett_num(i):10:ett_num(i+1);
        plot(tvals, numeval(GxFig(i,m), tvals))
        drawnow
    end
end

% --- Figure 2: q-vector trajectory ---
figure('Units','normal','Position',[.1 .1 .6 .8])
t_start = ett_num(1);
t_end   = ett_num(NI+1);
myt = t_start:10:t_end;
myq = zeros(3, length(myt));
for m=1:3
    subplot(3,1,m)
    hold on
    plot(myt, zeros(1,length(myt)), 'k')
    f0 = 0;
    startingIndex = 1;
    for i=1:NI
        tvals = ett_num(i):10:ett_num(i+1);
        if i==1
            qxFig = L*FpNum(1,m);
        else
            qxFig = s(i)*s(i-1)*f0 + L*FpNum(i,m);
        end
        vals = numeval(qxFig, tvals);
        plot(tvals, vals)
        drawnow
        f0 = vals(end);
        endingIndex = startingIndex - 1 + length(tvals);
        myq(m, startingIndex:endingIndex) = vals;
        startingIndex = endingIndex;
    end
end


% % --- Figure 3: 3D q-space trajectory (color = speed) ---
% figure('Units','normal','Position',[.15 .1 .6 .8])
% myqd = sqrt(sum(diff(myq,1,2).^2, 1));
% myqd_full = [myqd(1), myqd];
% myq_COLOR = myqd_full / max(myqd_full);
% for i=1:size(myq,2)
%     plot3(myq(1,i), myq(2,i), myq(3,i), 'color', [1-myq_COLOR(i) myq_COLOR(i) 0], 'Marker', 'o')
%     hold on;
%     drawnow
% end


% --- Figure 4: b-matrix element evolution ---
figure('Units','normal','Position',[.2 .1 .75 .85])
for m=1:3
    for n=1:3
        subplot(3,3,(m-1)*3+n)
        hold on
        t_start = ett_num(1);
        t_end   = ett_num(NI+1);
        myt = t_start:10:t_end;
        myb = zeros(1, length(myt));
        plot(myt, zeros(1,length(myt)), 'k')
        startingIndex = 1;
        f0 = 0;
        for i=1:NI
            tvals = ett_num(i):10:ett_num(i+1);
            if i==1
                % integrate symbolically with tp as both variable and upper limit
                bxFig = L^2*int(Fp(1,m)*Fp(1,n), tp, tt(i), tp);
                % substitute tt lower limit with numeric value
                bxFig = subs(bxFig, tt(i), ett_num(i));
                % substitute all remaining symbolic vars numerically
                bxFig = subs(bxFig, all_syms, all_vals);
                f = matlabFunction(bxFig, 'Vars', tp);
                % first interval: plot relative to start (tp goes 0..dt)
                dt_i = ett_num(i+1) - ett_num(i);
                vals = f(0:10:dt_i);
                plot(tvals, vals)
            else
                FF_m = sym(0);
                FF_n = sym(0);
                for j=1:i-1
                    FF_m = FF_m + F(j,m)*s(j);
                    FF_n = FF_n + (n~=m)*F(j,n)*s(j);
                end
                FF_m = FF_m + Fp(i,m)*s(i);
                FF_n = FF_n + (n~=m)*Fp(i,n)*s(i);
                bxFig = f0 + L^2*int(FF_m*FF_n, tp, tt(i), tp);
                % substitute all tt times and numeric vars
                for j=1:i
                    bxFig = subs(bxFig, tt(j), ett_num(j));
                end
                bxFig = subs(bxFig, all_syms, all_vals);
                f = matlabFunction(bxFig, 'Vars', tp);
                vals = f(tvals);
                plot(tvals, vals)
            end
            drawnow
            endingIndex = startingIndex - 1 + length(tvals);
            myb(startingIndex:endingIndex) = vals;
            startingIndex = endingIndex;
            f0 = vals(end);
        end
        title(['b(' num2str(m) ',' num2str(n) ')'])
        xlabel('time (us)')
    end
end
