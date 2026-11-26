function keep = sort_merge_events(t,c,a,xs,ys,P,FS)
% Greedy strongest-first nonmaximum suppression. Only retained events suppress.
t=t(:); c=c(:); a=a(:); n=numel(t); keep=false(n,1);
if n==0, return; end
assert(issorted(t),'Events must be sorted in time');
W=max(1,round(P.mergeMs*FS/1000));
D=hypot(xs(:)-xs(:)',ys(:)-ys(:)') <= P.mergeUm;
lo=zeros(n,1); hi=lo; l=1; h=1;
for i=1:n
    while t(l)<t(i)-W, l=l+1; end
    h=max(h,i);
    while h<n && t(h+1)<=t(i)+W, h=h+1; end
    lo(i)=l; hi(i)=h;
end
[~,order]=sortrows([a,(1:n)'],[1 2]);
blocked=false(n,1);
for i=order'
    if blocked(i), continue; end
    keep(i)=true;
    j=(lo(i):hi(i))';
    blocked(j(D(c(i),c(j))))=true;
end
end
