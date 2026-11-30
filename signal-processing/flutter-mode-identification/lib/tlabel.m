function h = tlabel (l, str, x, y)

%       tlabel ('trait', 'titre', 'g/d')
%       tlabel ('trait', 'titre', x, y)

a = get(gcf,'CurrentAxes');

rect = get(gca,'position');

axes('position',[rect(1) rect(2)+rect(4) rect(3) 0.06],'Visible','off');

Xlim = get(gca,'XLim');
Ylim = get(gca,'YLim');

if find(l == ':' | l == 'o' | l == 'x' | l == '+' | l == '*' | l == 's' | l == 'd' | l == '^' | l == 'p' | l == 'h')
	marker = 1;
	dx = 0.01;
else
	marker = 0;
	dx = 0.1;
end


if nargin == 4
	xt = x + 1.2*dx ;
	align = 'Left';

	xl = x;
	yl = y;
else
	if x == 'g',
	        xt = 0.05 + 1.2*dx ;
        	align = 'Left';
	elseif x == 'd'
        	xt = 0.95;
        	align = 'Right';
	end

	t = text(xt, 0.5, str, 'HorizontalAlignment',align,'VerticalAlignment','Middle');
	r = get(t,'Extent');

	xl = r(1)-1.2*dx;
	yl = 0.5;
end

t = text(xt, yl, str, 'HorizontalAlignment',align,'VerticalAlignment','Middle');
hold on;

if marker
	h = plot([xl],[yl],l);
else
	h = plot([xl xl+dx],[yl yl],l);
end 

set(gca,'Xlimmode','manual');
set(gca,'Ylimmode','manual');

set(gca,'Xlim',[0 1]);
set(gca,'Ylim',[0 1]);

%Xlim = get(gca,'XLim')
%Ylim = get(gca,'YLim')

hold off;

set(gcf,'CurrentAxes',a);


