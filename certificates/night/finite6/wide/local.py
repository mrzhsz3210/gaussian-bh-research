from build import source

def localized():
    src=source()
    def edit(old,new):
        nonlocal src
        if src.count(old)!=1:raise ValueError(old)
        src=src.replace(old,new)
    edit('I penalty=0;','I left_cost[6]{},right_cost[6]{};')
    edit('if(!truth)penalty=interpol();','if(!truth)interpol();')
    edit('I interpol() const {','void interpol() {')
    edit('        I left=0,right=0;','')
    edit('left+=max(I(0),change)*(positive?q.up[i]:q.down[i]);','left_cost[i]=(max(I(0),change)/4000+1)*l;')
    edit('right+=max(I(0),change)*(positive?q.up[i]:q.down[i]);','right_cost[i]=(max(I(0),change)/4000+1)*r;')
    edit('''        I l=node.pos-max(I(q.low),node.left),r=min(I(q.high),node.right)-node.pos;
        return max((left/4000+1)*l,(right/4000+1)*r);''','')
    edit('    for(int i=0;i<6;i++)if(q.up[i]||q.down[i]){','''    I delta=max(abs(gate.z-node.prev),abs(gate.z-node.next))+2;
    I extra=(abs(cond.v)+cond.da+cond.db+cond.dc+8)*delta/Q+1;
    I left=0,right=0;
    for(int i=0;i<6;i++)if(q.up[i]||q.down[i]){''')
    edit('I a=S*q.anch[i],b=a;', 'I a=S*q.anch[i],b=a,m=a;')
    edit('a+=u*(u>=0?l:h);b+=u*(u>=0?h:l);','''a+=u*(u>=0?l:h);b+=u*(u>=0?h:l);
            if((u>=0)==(e.last<=A/2))m+=u*(S-cond.norm.lower(-r.hi-extra)/(P/S));
            else m+=u*(cond.norm.lower(r.lo-extra)/(P/S));''')
    edit('        low+=a*e.w[i][a<0];','''        I amount=e.last<=A/2?min(q.up[i],(max(I(0),m)+S-1)/S)
                            :min(q.down[i],(max(I(0),-m)+S-1)/S);
        left+=amount*e.left_cost[i];right+=amount*e.right_cost[i];
        low+=a*e.w[i][a<0];''')
    edit('return e.debit(low,high,e.mid);','return e.debit(low,high,e.mid)+max(left,right);')
    edit('node.extra+x.penalty+y.penalty+', 'node.extra+')
    return src
