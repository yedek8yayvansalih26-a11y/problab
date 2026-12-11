(function(){
'use strict';
const clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
const pm=(k,l)=>Math.exp(-l)*(l**k)/Number(fact(k));
const bnTail=(id,nm,it,lN,dN,mnN,mxN,lp,dp,lK,dK,acc)=>T2(id,nm,it,'P = Σ C(N,j)·p^j·(1−p)^(N−j), j ≥ K',[['N',lN,dN,mnN,mxN],['p',lp,dp,.05,.98,.01],['K',lK,dK,1,mxN]],p=>{const K=Math.min(p.K,p.N);return{a:acc.replace('{K}',K),t:clamp(tail(p.N,K,p.p),0,1),h:'Binom kuyruğu',s:()=>bcn(p.N,p.p)>=K}});
const bnMax=(id,nm,it,lN,dN,mnN,mxN,lp,dp,lK,dK,acc)=>T2(id,nm,it,'P = 1 − Σ C(N,j)·p^j·(1−p)^(N−j), j > K',[['N',lN,dN,mnN,mxN],['p',lp,dp,.02,.95,.01],['K',lK,dK,0,mxN]],p=>{const K=Math.min(p.K,p.N);return{a:acc.replace('{K}',K),t:clamp(1-tail(p.N,K+1,p.p),0,1),h:'1 − binom kuyruğu',s:()=>bcn(p.N,p.p)<=K}});
const bnEq=(id,nm,it,lN,dN,mnN,mxN,lp,dp,lK,dK,acc)=>T2(id,nm,it,'P = C(N,K)·p^K·(1−p)^(N−K)',[['N',lN,dN,mnN,mxN],['p',lp,dp,.05,.95,.05],['K',lK,dK,0,mxN]],p=>{const K=Math.min(p.K,p.N);return{a:acc.replace('{K}',K),t:clamp(bt(p.N,K,p.p),0,1),h:`C(${p.N},${K})·p^${K}·(1−p)^${p.N-K}`,s:()=>bcn(p.N,p.p)==K}});
const bnAll=(id,nm,it,lN,dN,mnN,mxN,lp,dp,acc)=>T2(id,nm,it,'P = p^N',[['N',lN,dN,mnN,mxN],['p',lp,dp,.1,.99,.01]],p=>({a:acc,t:clamp(p.p**p.N,0,1),h:`${p.p}^${p.N}`,s:()=>bcn(p.N,p.p)==p.N}));
const bnNone=(id,nm,it,lN,dN,mnN,mxN,lp,dp,acc)=>T2(id,nm,it,'P = (1−p)^N',[['N',lN,dN,mnN,mxN],['p',lp,dp,.01,.6,.01]],p=>({a:acc,t:clamp((1-p.p)**p.N,0,1),h:`(1−${p.p})^${p.N}`,s:()=>bcn(p.N,p.p)==0}));
const bnAny=(id,nm,it,lN,dN,mnN,mxN,lp,dp,acc)=>T2(id,nm,it,'P = 1 − (1−p)^N',[['N',lN,dN,mnN,mxN],['p',lp,dp,.02,.95,.01]],p=>({a:acc,t:clamp(1-(1-p.p)**p.N,0,1),h:`1 − (1−${p.p})^${p.N}`,s:()=>any(p.N,()=>rf()<p.p)}));
const bnWeek=(id,nm,it,lp,dp,lK,dK,acc)=>T2(id,nm,it,'P = Σ C(7,j)·p^j·(1−p)^(7−j), j ≥ K',[['p',lp,dp,.1,.95,.05],['K',lK,dK,1,7]],p=>({a:acc.replace('{K}',p.K),t:clamp(tail(7,p.K,p.p),0,1),h:'Binom kuyruğu (7 gün)',s:()=>bcn(7,p.p)>=p.K}));
const hyDist=(id,nm,it,lN,dN,mnN,mxN,lK,dK,lM,dM)=>H2(id,nm,it,'P(j) = C(K,j)·C(N−K,M−j) / C(N,M)',[['N',lN,dN,mnN,mxN],['K',lK,dK,1,mxN],['M',lM,dM,1,15]],p=>[p.N,Math.min(p.K,p.N),Math.min(p.M,p.N)]);
const hyAny=(id,nm,it,lN,dN,mnN,mxN,lK,dK,lM,dM,acc)=>T2(id,nm,it,'P = 1 − C(N−K,M) / C(N,M)',[['N',lN,dN,mnN,mxN],['K',lK,dK,1,mxN],['M',lM,dM,1,20]],p=>{const K=Math.min(p.K,p.N),M=Math.min(p.M,p.N);return{a:acc,t:clamp(1-C(p.N-K,M)/C(p.N,M),0,1),h:`1 − C(${p.N-K},${M}) / C(${p.N},${M})`,s:()=>shuf(p.N).slice(0,M).some(x=>x<K)}});
const hyAll=(id,nm,it,lN,dN,mnN,mxN,lK,dK,lM,dM,acc)=>T2(id,nm,it,'P = C(K,M) / C(N,M)',[['N',lN,dN,mnN,mxN],['K',lK,dK,1,mxN],['M',lM,dM,1,10]],p=>{const K=Math.min(p.K,p.N),M=Math.min(p.M,p.N);return{a:acc,t:clamp(C(K,M)/C(p.N,M),0,1),h:`C(${K},${M}) / C(${p.N},${M})`,s:()=>shuf(p.N).slice(0,M).every(x=>x<K)}});
const poEq=(id,nm,it,ll,dl,mnl,mxl,lK,dK,acc)=>T2(id,nm,it,'P = e^(−λ)·λ^K / K!',[['l',ll,dl,mnl,mxl,.5],['K',lK,dK,0,12]],p=>({a:acc.replace('{K}',p.K),t:clamp(pm(p.K,p.l),0,1),h:`e^(−${p.l})·${p.l}^${p.K} / ${p.K}!`,s:()=>{let c=0,u=ex(p.l);while(u<1){c++;u+=ex(p.l)}return c==p.K}}));
const poTail=(id,nm,it,ll,dl,mnl,mxl,lK,dK,acc)=>T2(id,nm,it,'P = 1 − Σ e^(−λ)·λ^j / j!, j < K',[['l',ll,dl,mnl,mxl,.5],['K',lK,dK,1,12]],p=>{let q=0;for(let j=0;j<p.K;j++)q+=pm(j,p.l);return{a:acc.replace('{K}',p.K),t:clamp(1-q,0,1),h:'1 − Poisson toplamı',s:()=>{let c=0,u=ex(p.l);while(u<1){c++;u+=ex(p.l)}return c>=p.K}}});
const poMax=(id,nm,it,ll,dl,mnl,mxl,lK,dK,acc)=>T2(id,nm,it,'P = Σ e^(−λ)·λ^j / j!, j ≤ K',[['l',ll,dl,mnl,mxl,.5],['K',lK,dK,0,15]],p=>{let q=0;for(let j=0;j<=p.K;j++)q+=pm(j,p.l);return{a:acc.replace('{K}',p.K),t:clamp(q,0,1),h:'Poisson toplamı',s:()=>{let c=0,u=ex(p.l);while(u<1){c++;u+=ex(p.l)}return c<=p.K}}});
const exLe=(id,nm,it,lL,dL,mnL,mxL,sL,lT,dT,mnT,mxT,sT,acc)=>T2(id,nm,it,'P = 1 − e^(−T/L)',[['L',lL,dL,mnL,mxL,sL],['T',lT,dT,mnT,mxT,sT]],p=>({a:acc.replace('{T}',p.T),t:clamp(1-Math.exp(-p.T/p.L),0,1),h:`1 − e^(−${p.T}/${p.L})`,s:()=>ex(1/p.L)<=p.T}));
const exGe=(id,nm,it,lL,dL,mnL,mxL,sL,lT,dT,mnT,mxT,sT,acc)=>T2(id,nm,it,'P = e^(−T/L)',[['L',lL,dL,mnL,mxL,sL],['T',lT,dT,mnT,mxT,sT]],p=>({a:acc.replace('{T}',p.T),t:clamp(Math.exp(-p.T/p.L),0,1),h:`e^(−${p.T}/${p.L})`,s:()=>ex(1/p.L)>=p.T}));
const nmGe=(id,nm,it,lM,dM,mnM,mxM,sM,lS,dS,mnS,mxS,sS,lH,dH,mnH,mxH,sH,acc)=>T2(id,nm,it,'P = 1 − Φ((H−μ)/σ)',[['M',lM,dM,mnM,mxM,sM],['S',lS,dS,mnS,mxS,sS],['H',lH,dH,mnH,mxH,sH]],p=>({a:acc.replace('{H}',p.H),t:clamp(1-Phi((p.H-p.M)/p.S),0,1),h:`1 − Φ((${p.H}−${p.M})/${p.S})`,s:()=>p.M+p.S*nrm()>=p.H}));
const nmLe=(id,nm,it,lM,dM,mnM,mxM,sM,lS,dS,mnS,mxS,sS,lH,dH,mnH,mxH,sH,acc)=>T2(id,nm,it,'P = Φ((H−μ)/σ)',[['M',lM,dM,mnM,mxM,sM],['S',lS,dS,mnS,mxS,sS],['H',lH,dH,mnH,mxH,sH]],p=>({a:acc.replace('{H}',p.H),t:clamp(Phi((p.H-p.M)/p.S),0,1),h:`Φ((${p.H}−${p.M})/${p.S})`,s:()=>p.M+p.S*nrm()<=p.H}));
const nmTol=(id,nm,it,lS,dS,mnS,mxS,sS,lT,dT,mnT,mxT,sT,acc)=>T2(id,nm,it,'P = 2·Φ(tol/σ) − 1',[['S',lS,dS,mnS,mxS,sS],['T',lT,dT,mnT,mxT,sT]],p=>({a:acc.replace('{T}',p.T),t:clamp(2*Phi(p.T/p.S)-1,0,1),h:`2·Φ(${p.T}/${p.S}) − 1`,s:()=>Math.abs(nrm()*p.S)<=p.T}));
const nmMean=(id,nm,it,lM,dM,mnM,mxM,lS,dS,mnS,mxS,sS,lT,dT,mnT,mxT,sT,acc)=>T2(id,nm,it,'P = 2·Φ(tol·√M / σ) − 1',[['M',lM,dM,mnM,mxM],['S',lS,dS,mnS,mxS,sS],['T',lT,dT,mnT,mxT,sT]],p=>({a:acc.replace('{T}',p.T),t:clamp(2*Phi(p.T*Math.sqrt(p.M)/p.S)-1,0,1),h:`2·Φ(${p.T}·√${p.M}/${p.S}) − 1`,s:()=>{let s=0;for(let i=0;i<p.M;i++)s+=nrm()*p.S;return Math.abs(s/p.M)<=p.T}}));
const geEq=(id,nm,it,lp,dp,lK,dK,mxK,acc)=>T2(id,nm,it,'P = (1−p)^(K−1)·p',[['p',lp,dp,.05,.9,.05],['K',lK,dK,1,mxK]],p=>({a:acc.replace('{K}',p.K),t:clamp((1-p.p)**(p.K-1)*p.p,0,1),h:`(1−${p.p})^${p.K-1}·${p.p}`,s:()=>{let i=1;while(rf()>=p.p)i++;return i==p.K}}));
const nbEq=(id,nm,it,lp,dp,lR,dR,lK,dK,acc)=>T2(id,nm,it,'P = C(K−1,R−1)·p^R·(1−p)^(K−R)',[['p',lp,dp,.1,.85,.05],['R',lR,dR,1,5],['K',lK,dK,2,18]],p=>{const K=Math.max(p.K,p.R);return{a:acc.replace('{R}',p.R).replace('{K}',K),t:clamp(C(K-1,p.R-1)*p.p**p.R*(1-p.p)**(K-p.R),0,1),h:`C(${K-1},${p.R-1})·p^${p.R}·(1−p)^${K-p.R}`,s:()=>{let c=0,i=0;while(c<p.R){i++;if(rf()<p.p)c++}return i==K}}});
const par2=(id,nm,it,lp1,dp1,lp2,dp2,acc)=>T2(id,nm,it,'P = 1 − (1−P₁)(1−P₂)',[['P1',lp1,dp1,.1,.99,.01],['P2',lp2,dp2,.1,.99,.01]],p=>({a:acc,t:clamp(1-(1-p.P1)*(1-p.P2),0,1),h:`1 − (1−${p.P1})(1−${p.P2})`,s:()=>rf()<p.P1||rf()<p.P2}));
const ser2=(id,nm,it,lp1,dp1,lp2,dp2,acc)=>T2(id,nm,it,'P = P₁·P₂',[['P1',lp1,dp1,.1,.99,.01],['P2',lp2,dp2,.1,.99,.01]],p=>({a:acc,t:clamp(p.P1*p.P2,0,1),h:`${p.P1}·${p.P2}`,s:()=>rf()<p.P1&&rf()<p.P2}));
const mix2=(id,nm,it,lA,dA,lp1,dp1,lp2,dp2,acc)=>T2(id,nm,it,'P = A·P₁ + (1−A)·P₂',[['A',lA,dA,.05,.95,.05],['P1',lp1,dp1,.05,.99,.01],['P2',lp2,dp2,.01,.95,.01]],p=>({a:acc,t:clamp(p.A*p.P1+(1-p.A)*p.P2,0,1),h:`${p.A}·${p.P1} + ${+(1-p.A).toFixed(2)}·${p.P2}`,s:()=>rf()<p.A?rf()<p.P1:rf()<p.P2}));
const agr2=(id,nm,it,lp1,dp1,lp2,dp2,acc)=>T2(id,nm,it,'P = P₁·P₂ + (1−P₁)(1−P₂)',[['P1',lp1,dp1,.5,.99,.01],['P2',lp2,dp2,.5,.99,.01]],p=>({a:acc,t:clamp(p.P1*p.P2+(1-p.P1)*(1-p.P2),0,1),h:`${p.P1}·${p.P2} + (1−${p.P1})(1−${p.P2})`,s:()=>(rf()<p.P1)==(rf()<p.P2)}));
const unifRatio=(id,nm,it,lA,dA,mnA,mxA,sA,lB,dB,mnB,mxB,sB,acc)=>T2(id,nm,it,'P = A / (A + B)',[['A',lA,dA,mnA,mxA,sA],['B',lB,dB,mnB,mxB,sB]],p=>({a:acc,t:clamp(p.A/(p.A+p.B),0,1),h:`${p.A} / (${p.A}+${p.B})`,s:()=>rf()*(p.A+p.B)<p.A}));
const unifPick=(id,nm,it,lN,dN,mnN,mxN,lK,dK,acc)=>T2(id,nm,it,'P = K / N',[['N',lN,dN,mnN,mxN],['K',lK,dK,1,mxN]],p=>{const K=Math.min(p.K,p.N);return{a:acc,t:clamp(K/p.N,0,1),h:`${K} / ${p.N}`,s:()=>rint(p.N)<K}});
const pair2=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = 1 / (2N − 1)',[['N',lN,dN,mnN,mxN]],p=>{const m=2*p.N;return{a:acc,t:1/(m-1),h:`1 / ${m-1}`,s:()=>{const a=shuf(m);return Math.floor(a.indexOf(0)/2)==Math.floor(a.indexOf(1)/2)}}});
const samePick=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = 1 / N',[['N',lN,dN,mnN,mxN]],p=>({a:acc,t:1/p.N,h:`1 / ${p.N}`,s:()=>rint(p.N)==rint(p.N)}));
const diffPick=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = (N − 1) / N',[['N',lN,dN,mnN,mxN]],p=>({a:acc,t:(p.N-1)/p.N,h:`${p.N-1} / ${p.N}`,s:()=>rint(p.N)!=rint(p.N)}));
const orderAdj=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = 2 / N',[['N',lN,dN,mnN,mxN]],p=>({a:acc,t:2/p.N,h:`2 / ${p.N}`,s:()=>{const a=shuf(p.N);return Math.abs(a.indexOf(0)-a.indexOf(1))==1}}));
const roundAdj=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = 2 / (N − 1)',[['N',lN,dN,mnN,mxN]],p=>({a:acc,t:2/(p.N-1),h:`2 / ${p.N-1}`,s:()=>{const a=shuf(p.N),i=a.indexOf(0),j=a.indexOf(1),d=Math.abs(i-j);return d==1||d==p.N-1}}));
const derange=(id,nm,it,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = Σ (−1)^k / k!, k = 0…N',[['N',lN,dN,mnN,mxN]],p=>({a:acc,t:clamp(ar(p.N+1).reduce((a,k)=>a+(k%2?-1:1)/Number(fact(k)),0),0,1),h:'Σ (−1)^k / k!',s:()=>shuf(p.N).every((x,i)=>x!=i)}));
const meetWin=(id,nm,it,lT,dT,mnT,mxT,lW,dW,acc)=>T2(id,nm,it,'P = 1 − (1 − w/T)²',[['T',lT,dT,mnT,mxT,5],['W',lW,dW,2,mxT,2]],p=>{const W=Math.min(p.W,p.T);return{a:acc.replace('{W}',W),t:clamp(1-(1-W/p.T)**2,0,1),h:`1 − (1−${W}/${p.T})²`,s:()=>Math.abs(rf()-rf())*p.T<=W}});
const noOverlap=(id,nm,it,lD,dD,acc)=>T2(id,nm,it,'P = (1 − d)²',[['d',lD,dD,.05,.45,.05]],p=>({a:acc,t:clamp((1-p.d)**2,0,1),h:`(1−${p.d})²`,s:()=>Math.abs(rf()-rf())>=p.d}));
const distLe=(id,nm,it,lD,dD,acc)=>T2(id,nm,it,'P = 1 − (1 − d)²',[['d',lD,dD,.1,.9,.05]],p=>({a:acc.replace('{d}',p.d),t:clamp(1-(1-p.d)**2,0,1),h:`1 − (1−${p.d})²`,s:()=>Math.abs(rf()-rf())<=p.d}));
const ringHit=(id,nm,it,lR1,dR1,lR2,dR2,acc)=>T2(id,nm,it,'P = (r₂² − r₁²) / 100',[['r1',lR1,dR1,1,8],['r2',lR2,dR2,2,10]],p=>{const r1=Math.min(p.r1,p.r2-1),r2=Math.max(p.r2,r1+1);return{a:acc,t:(r2*r2-r1*r1)/100,h:`(${r2}²−${r1}²) / 100`,s:()=>{for(;;){const x=20*rf()-10,y=20*rf()-10,d=x*x+y*y;if(d<=100)return d>=r1*r1&&d<=r2*r2}}}});
const innerSq=(id,nm,it,la,da,acc)=>T2(id,nm,it,'P = (a / 10)²',[['a',la,da,1,9]],p=>({a:acc,t:(p.a/10)**2,h:`(${p.a}/10)²`,s:()=>rf()*10<p.a&&rf()*10<p.a}));
const marginSq=(id,nm,it,ld,dd,acc)=>T2(id,nm,it,'P = (1 − 2d)²',[['d',ld,dd,.05,.45,.05]],p=>({a:acc,t:clamp((1-2*p.d)**2,0,1),h:`(1−2·${p.d})²`,s:()=>{const x=rf(),y=rf();return x>=p.d&&x<=1-p.d&&y>=p.d&&y<=1-p.d}}));
const maxLe=(id,nm,it,lN,dN,lX,dX,acc)=>T2(id,nm,it,'P = x^N',[['N',lN,dN,2,10],['X',lX,dX,.2,.95,.05]],p=>({a:acc.replace('{X}',p.X),t:clamp(p.X**p.N,0,1),h:`${p.X}^${p.N}`,s:()=>ar(p.N).every(()=>rf()<=p.X)}));
const minGe=(id,nm,it,lN,dN,lX,dX,acc)=>T2(id,nm,it,'P = (1 − x)^N',[['N',lN,dN,2,10],['X',lX,dX,.05,.7,.05]],p=>({a:acc.replace('{X}',p.X),t:clamp((1-p.X)**p.N,0,1),h:`(1−${p.X})^${p.N}`,s:()=>ar(p.N).every(()=>rf()>=p.X)}));
const run3=(id,nm,it,lN,dN,lP,dP,acc)=>T2(id,nm,it,'P = durum geçişlerinden (Markov)',[['N',lN,dN,3,16],['p',lP,dP,.2,.9,.05]],p=>{let st=[1,0,0],d=0;for(let i=0;i<p.N;i++){const nx=[0,0,0];for(let j=0;j<3;j++){nx[0]+=st[j]*(1-p.p);if(j==2)d+=st[j]*p.p;else nx[j+1]+=st[j]*p.p}st=nx}return{a:acc,t:clamp(d,0,1),h:'Markov zinciri',s:()=>{let r=0;for(let i=0;i<p.N;i++){if(rf()<p.p){if(++r>=3)return true}else r=0}return false}}});
const noAdj2=(id,nm,it,lN,dN,lP,dP,acc)=>T2(id,nm,it,'P = durum yinelemesi',[['N',lN,dN,2,24],['p',lP,dP,.05,.5,.05]],p=>{let a=1,b=0;for(let i=0;i<p.N;i++){const na=(a+b)*(1-p.p),nb=a*p.p;a=na;b=nb}return{a:acc,t:clamp(a+b,0,1),h:'durum yinelemesi',s:()=>{let q=0;for(let i=0;i<p.N;i++){const m=rf()<p.p;if(m&&q)return false;q=m?1:0}return true}}});
const bday=(id,nm,it,lM,dM,mnM,mxM,lN,dN,mnN,mxN,acc)=>T2(id,nm,it,'P = 1 − M·(M−1)·… / M^N',[['M',lM,dM,mnM,mxM],['N',lN,dN,mnN,mxN]],p=>{const N=Math.min(p.N,p.M);return{a:acc,t:clamp(1-ar(N).reduce((a,i)=>a*(p.M-i)/p.M,1),0,1),h:`1 − permütasyon / ${p.M}^${N}`,s:()=>new Set(ar(N).map(()=>rint(p.M))).size<N}});
const allSlots=(id,nm,it,lK,dK,lN,dN,acc)=>T2(id,nm,it,'P = Σ (−1)^j·C(K,j)·(K−j)^N / K^N',[['K',lK,dK,2,5],['N',lN,dN,3,14]],p=>{const N=Math.max(p.N,p.K);let t=0;for(let j=0;j<=p.K;j++)t+=(j%2?-1:1)*C(p.K,j)*(p.K-j)**N;return{a:acc,t:clamp(t/p.K**N,0,1),h:'dahil-hariç tutma',s:()=>new Set(ar(N).map(()=>rint(p.K))).size==p.K}});
const pollErr=(id,nm,it,lN,dN,lp,dp,lE,dE,acc)=>T2(id,nm,it,'P = Σ C(n,j)·p^j·(1−p)^(n−j), |j/n − p| ≤ d',[['n',lN,dN,10,100],['p',lp,dp,.1,.9,.05],['d',lE,dE,.02,.2,.01]],p=>{let t=0;for(let j=0;j<=p.n;j++)if(Math.abs(j/p.n-p.p)<=p.d+1e-9)t+=bt(p.n,j,p.p);return{a:acc.replace('{d}',p.d),t:clamp(t,0,1),h:'binom aralığı',s:()=>Math.abs(bcn(p.n,p.p)/p.n-p.p)<=p.d+1e-9}});
const med3Le=(id,nm,it,lX,dX,acc)=>T2(id,nm,it,'P = 3x² − 2x³',[['X',lX,dX,.1,.9,.05]],p=>({a:acc.replace('{X}',p.X),t:clamp(3*p.X**2-2*p.X**3,0,1),h:`3·${p.X}² − 2·${p.X}³`,s:()=>{const a=[rf(),rf(),rf()].sort();return a[1]<=p.X}}));
const equalBin=(id,nm,it,lN,dN,lp,dp,acc)=>T2(id,nm,it,'P = Σ [C(N,j)·p^j·(1−p)^(N−j)]²',[['N',lN,dN,2,25],['p',lp,dp,.2,.9,.05]],p=>({a:acc,t:clamp(ar(p.N+1).reduce((a,j)=>a+bt(p.N,j,p.p)**2,0),0,1),h:'Σ P(j)²',s:()=>bcn(p.N,p.p)==bcn(p.N,p.p)}));
const kCheck3=(id,nm,it,lp,dp,lN,dN,acc)=>T2(id,nm,it,'P = (1 − (1−p)³)^N',[['p',lp,dp,.2,.9,.05],['N',lN,dN,1,12]],p=>({a:acc,t:clamp((1-(1-p.p)**3)**p.N,0,1),h:`(1 − (1−${p.p})³)^${p.N}`,s:()=>ar(p.N).every(()=>any(3,()=>rf()<p.p))}));
const emptyBox=(id,nm,it,lN,dN,lM,dM,acc)=>T2(id,nm,it,'P = ((N−1)/N)^M',[['N',lN,dN,2,15],['M',lM,dM,1,25]],p=>({a:acc,t:clamp(((p.N-1)/p.N)**p.M,0,1),h:`(${p.N-1}/${p.N})^${p.M}`,s:()=>ar(p.M).every(()=>rint(p.N)!=0)}));

/* 1) Güneş Enerjisi ve Fotovoltaik (e227-e236) */
bnTail('e227','☀️ Çatı Paneli Verimliliği','N güneş panelinin her biri p olasılıkla tam verim üretir; en az K panel verimli mi?','Panel sayısı N',12,3,30,'Verim olasılığı p',.8,'En az verimli K',9,'En az {K} panel verimli');
hyDist('e228','🔋 İnverter Kalite Seçimi','Depodaki N inverterin K tanesi yüksek verimli; M adet seçilince kaçı yüksek verimli olur?','Toplam inverter',24,8,45,'Yüksek verimli K',9,'Seçilen M',6);
poTail('e229','⚡ Bulut Geçişi Sayısı','Saatte ortalama λ bulut gölgesi oluşur (Poisson); bir saatte en az K gölge geçer mi?','λ (gölge/saat)',3,.5,8,'En az gölge K',4,'En az {K} gölge geçişi');
exLe('e230','🔌 Mikro-İnverter Tepki Süresi','Arıza sonrası toparlanma süresi ortalama L saniyedir (üstel); en çok T saniyede düzelir mi?','Ortalama L (sn)',4,1,15,1,'Sınır T (sn)',5,1,20,1,'En çok {T} sn sürer');
nmGe('e231','🌞 Günlük Solar Işınım','Günlük ışınım miktarı Normal(μ, σ) kWh/m²’dir; hedef eşik H’yi aşar mı?','Ortalama μ',5.2,2,8,.2,'Sapma σ',.8,.2,2,.1,'Hedef H',5,2,8,.2,'Işınım ≥ {H}');
bnAll('e232','🧭 Güneş Takip Motoru','N güneş takip motorunun her biri p olasılıkla günü hatasız tamamlar; hepsi hatasız mı?','Motor sayısı N',6,2,15,'Başarı olasılığı p',.92,'Tüm motorlar hatasız');
par2('e233','🔆 Çift MPPT Devre Güvenliği','İki bağımsız MPPT devresinin çalışma olasılıkları P₁ ve P₂; en az biri devrede kalır mı?','Devre 1 olasılığı',.95,'Devre 2 olasılığı',.9,'En az bir devre aktif');
unifRatio('e234','⏱️ Güneşli Saat Payı','Gün içinde A saat doğrudan güneş, B saat gölge var; rastgele seçilen anda güneş doğrudan mı?','Güneşli saat A',9,1,16,1,'Gölgeli saat B',5,1,16,1,'Doğrudan güneş var');
nmTol('e235','🌡️ Panel Sıcaklık Sapması','Panel yüzey sıcaklığının idealden sapması Normal(0, σ) °C’dir; |sapma| ≤ tol °C mı?','Sapma σ (°C)',2,.5,6,.5,'Tolerans (°C)',3,.5,10,.5,'|Sapma| ≤ {T} °C');
hyAny('e236','🔍 Hücre Mikro-Çatlak Tarama','N hücreden K tanesinde mikro çatlak var; M hücre incelenince en az bir çatlak yakalanır mı?','Hücre sayısı N',30,10,60,'Çatlaklı K',4,'İncelenen M',6,'En az bir çatlak bulunur');

/* 2) Rüzgâr ve Hidroelektrik Enerji (e237-e246) */
bnTail('e237','🌬️ Açık Deniz Türbin Dizisi','N deniz türbininin her biri p olasılıkla nominal rüzgâr yakalar; en az K türbin üretir mi?','Türbin sayısı N',10,3,25,'Uygun rüzgâr p',.7,'En az aktif K',7,'En az {K} türbin aktif');
exGe('e238','💨 Sabit Rüzgâr Esme Süresi','Uygun rüzgâr esiş süresi ortalama L saat olan üstel dağılımdır; en az T saat kesintisiz eser mi?','Ortalama L (saat)',6,2,20,1,'Hedef T (saat)',8,1,24,1,'En az {T} saat eser');
nmGe('e239','🌊 Baraj Havza Debisi','Mevsimlik akış hızı Normal(μ, σ) m³/sn’dir; türbin verim eşiği H aşılır mı?','Ortalama μ',120,40,300,10,'Sapma σ',25,5,60,5,'Eşik H',110,40,300,10,'Debi ≥ {H}');
bnMax('e240','🛠️ Türbin Kanat Bakım Limiti','N türbin kanadının her biri p olasılıkla yıllık bakım gerektirir; en çok K bakım gerekir mi?','Kanat sayısı N',15,3,30,'Bakım olasılığı p',.15,'En çok K bakım',3,'En çok {K} bakım');
poMax('e241','🦢 Göçmen Kuş Geçiş Güvenliği','Saatte ortalama λ kuş sürüsü yaklaşır (Poisson); radarın en çok K kez hız kesmesi gerekir mi?','λ (sürü/saat)',2,.5,7,'En çok K yavaşlama',3,'En çok {K} yavaşlama');
ser2('e242','⚡ Türbin ve Trafo Uyumu','Türbin mekanik sağlığı P₁ ve trafo bağlantısı P₂ bağımsızdır; ikisi birden sorunsuz çalışır mı?','Türbin olasılığı',.92,'Trafo olasılığı',.96,'Sistem tam iletimde');
hyDist('e243','⚙️ Jeneratör Rulman Stoklama','N rulmanın K tanesi seramik kaplı; M rulman seçilince kaçı seramik kaplı olur?','Toplam rulman',28,10,50,'Seramik K',11,'Seçilen M',6);
bnEq('e244','💧 Hidro-Türbin Kapak Açılımı','N su kapağının her biri p olasılıkla otomatik açılır; tam K kapak açılır mı?','Kapak sayısı N',8,2,16,'Açılma p',.85,'Tam K kapak',7,'Tam {K} kapak açılır');
nmMean('e245','📡 Rüzgâr Hızı Ortalama Ölçümü','M bağımsız anemometre ölçümü Normal(0, σ) m/s hatalıdır; ortalamanın |hatası| ≤ tol kalır mı?','Sensör sayısı M',4,1,20,'Sapma σ (m/s)',1.2,.2,4,.2,'Tolerans (m/s)',1,.2,4,.2,'|Ortalama hata| ≤ {T}');
geEq('e246','🌀 İlk Tam Güç Saati','Her saatte rüzgârın eşiği geçme olasılığı p; ilk tam güç üretimi tam K. saatte mi başlar?','Eşik geçme p',.35,'Hedef saat K',3,12,'İlk tam güç {K}. saatte');

/* 3) Akıllı Şebeke ve Enerji Depolama (e247-e256) */
bnTail('e247','🔋 Lityum Hücre Modülü','N pil hücresinin her biri p olasılıkla tam kapasitededir; en az K hücre tam kapasitede mi?','Hücre sayısı N',16,4,32,'Tam kapasite p',.88,'En az K hücre',14,'En az {K} hücre tam');
par2('e248','⚡ Çift Yönlü Şarj İstasyonu','İki hızlı şarj portunun erişilebilir olma olasılıkları P₁ ve P₂; en az biri boş mu?','Port 1 boş p₁',.75,'Port 2 boş p₂',.7,'En az bir port boş');
mix2('e249','🔌 Yeşil Tarife Kullanımı','Abonelerin A oranı akıllı sayaçlıdır; akıllı sayaçlıların P₁’i, diğerlerinin P₂’si gece şarjı seçer; rastgele abone gece şarjı mı seçer?','Akıllı sayaç A',.6,'Akıllıda oran p₁',.75,'Diğerinde p₂',.25,'Abone gece şarjı seçer');
poTail('e250','⚖️ Şebeke Dengeleme Talebi','Saatte ortalama λ ani yük talebi gelir (Poisson); en az K kez batarya devreye girer mi?','λ (talep/saat)',3.5,.5,9,'En az K talep',4,'En az {K} talep gelir');
exLe('e251','🚨 Kesinti Yedekleme Hızı','Yedek bataryanın tam devreye girme süresi ortalama L ms’dir (üstel); en çok T ms’de devreye girer mi?','Ortalama L (ms)',12,2,40,2,'Sınır T (ms)',20,5,60,5,'En çok {T} ms sürer');
nmLe('e252','🏠 Akıllı Ev Tüketim Sınırı','Saatlik ev tüketimi Normal(μ, σ) kWh’tır; eko-sınır H’nin altında kalır mı?','Ortalama μ (kWh)',1.8,.5,5,.1,'Sapma σ',.4,.1,1.5,.1,'Eko-sınır H',2.2,.5,5,.1,'Tüketim ≤ {H} kWh');
bnNone('e253','🛡️ Aşırı Gerilim Koruması','N trafo hattının her birinde p olasılıkla pik oluşur; hiçbir hatta pik oluşmaz mı?','Hat sayısı N',10,2,25,'Pik olasılığı p',.04,'Hiç pik oluşmaz');
hyAll('e254','🔌 Akıllı Sayaç Doğrulama','N sayacın K tanesi yeni kalibre edilmiş; M sayaç rastgele seçilince hepsi kalibreli çıkar mı?','Sayaç sayısı N',25,6,45,'Kalibreli K',18,'Seçilen M',4,'Hepsi kalibreli çıkar');
kCheck3('e255','📡 Üçlü Şebeke İzleme','Her izleme katmanı voltaj sapmasını p olasılıkla yakalar (3 katman); N sapmanın tamamı yakalanır mı?','Katman başarısı p',.7,'Sapma sayısı N',4,'Tüm sapmalar yakalanır');
noAdj2('e256','🔆 Kesintisiz Mikro-Şebeke','N gün boyunca her gün şebeke uyarısı çıkma olasılığı p; art arda iki gün uyarı çıkmaz mı?','Gün sayısı N',14,3,25,'Günlük uyarı p',.2,'Art arda iki uyarı yok');

/* 4) Deniz, Okyanus ve Resif Ekolojisi (e257-e266) */
bnTail('e257','🪸 Mercan Polip Tutunması','N mercan lavrasının her biri p olasılıkla resife tutunur; en az K tutunma olur mu?','Larva sayısı N',20,5,40,'Tutunma p',.65,'En az tutunan K',12,'En az {K} polip tutunur');
hyDist('e258','🐢 Deniz Kaplumbağası Yuvası','Sahildeki N yuvanın K tanesi koruma kafesli; M yuva seçilince kaçı kafesli çıkar?','Yuva sayısı N',30,8,50,'Kafesli K',18,'Seçilen M',6);
nmTol('e259','🌊 Deniz Suyu Tuzluluk Dengesi','Tuzluluk sapması Normal(0, σ) psu’dur; ekosistem güvenli aralığı ±tol içinde kalır mı?','Sapma σ (psu)',.6,.1,2,.1,'Tolerans (psu)',1,.2,3,.2,'|Sapma| ≤ {T} psu');
poEq('e260','🐬 Yunus Sürüsü Gözlemi','Koyda saatte ortalama λ yunus sürüsü gözlenir (Poisson); bir saatte tam K sürü görülür mü?','λ (sürü/saat)',2.5,.5,7,'Tam K sürü',2,'Tam {K} sürü görülür');
exGe('e261','🫧 Oksijen Zenginliği Süresi','Alg patlaması sonrası yüksek O₂ süresi ortalama L gündür (üstel); en az T gün sürer mi?','Ortalama L (gün)',10,2,30,1,'Süre T (gün)',12,2,40,2,'En az {T} gün sürer');
bnNone('e262','⚓ Çapa Hasarından Korunma','N teknenin her biri p olasılıkla deniz çayırına zarar verir; hiçbiri zarar vermez mi?','Tekne sayısı N',12,2,30,'Zarar olasılığı p',.05,'Deniz çayırı korunur');
bnAny('e263','🛰️ Petrol Sızıntısı Şamandırası','N akıllı şamandıranın her biri kirliliği p olasılıkla saptar; en az biri alarm verir mi?','Şamandıra N',5,1,15,'Saptama p',.75,'En az bir şamandıra uyarır');
hyAny('e264','🐟 Yavru Balık Çeşitliliği','Ağdaki N örneğin K tanesi yerli tür; M örnek incelenince en az bir yerli tür bulunur mu?','Örnek N',24,8,50,'Yerli tür K',6,'İncelenen M',5,'En az bir yerli tür');
unifPick('e265','🌊 Deniz Koruma Bölgesi','N kıyının K tanesi tam koruma statüsünde; rastgele seçilen kıyı koruma alanında mı?','Toplam kıyı N',30,5,60,'Korunan K',12,'Kıyı koruma alanında');
agr2('e266','🔬 İki Oşinograf Uyumu','İki uzman su örneğini P₁ ve P₂ olasılıkla doğru sınıflandırır; aynı kararda uzlaşırlar mı?','1. uzman doğruluğu',.88,'2. uzman doğruluğu',.84,'İki uzman uzlaşır');

/* 5) Orman Ekosistemi ve Biyoçeşitlilik (e267-e276) */
bnTail('e267','🌲 Meşe Fidanı Sağkalımı','Dikilen N meşe fidanının her biri p olasılıkla kışı atlatır; en az K fidan yaşar mı?','Fidan sayısı N',18,4,35,'Yaşama p',.75,'En az yaşayan K',13,'En az {K} fidan yaşar');
hyDist('e268','🍄 Orman Mantar Çeşitliliği','N örneğin K tanesi mikorizal yararlı mantar; M örnek incelenince kaçı mikorizal olur?','Örnek sayısı N',25,8,45,'Mikorizal K',10,'Seçilen M',5);
poMax('e269','🦉 Gece Baykuş Çağrısı','Gece saatte ortalama λ baykuş sesi duyulur (Poisson); bir saatte en çok K ses duyulur mu?','λ (ses/saat)',3,.5,8,'En çok K ses',4,'En çok {K} ses');
exLe('e270','🚒 Orman Ekibi Müdahalesi','Gözetleme kulesinden ihbara ulaşım ortalama L dakikadır (üstel); en çok T dakikada ulaşılır mı?','Ortalama L (dk)',9,2,25,1,'Sınır T (dk)',12,2,30,1,'En çok {T} dk ulaşım');
nmGe('e271','🌳 Ağaç Kanopi Örtüsü','Orman parselinde örtü oranı Normal(μ, σ) %’dir; ekosistem hedefi H % aşılır mı?','Ortalama μ (%)',68,30,90,2,'Sapma σ (%)',8,2,20,1,'Hedef H (%)',65,30,90,2,'Örtü ≥ %{H}');
bnAll('e272','🔭 Yangın Kulesi Kamerası','N gözetleme kamerasının her biri p olasılıkla kesintisiz çalışır; tüm kameralar aktif mi?','Kamera sayısı N',8,2,20,'Çalışma p',.94,'Tüm kameralar aktif');
par2('e273','🦌 Yaban Hayatı Koridoru','İki ekolojik geçidin her biri P₁ ve P₂ olasılıkla açıktır; canlı en az bir güvenli geçit bulur mu?','1. geçit açık p₁',.85,'2. geçit açık p₂',.8,'En az bir geçit açık');
derange('e274','🌳 Tohum Dağılımı Farklılaşması','N ana ağaçtan N tohum farklı parsellere düşer; hiçbiri kendi ağacının altına düşmez mi?','Ağaç sayısı N',6,2,10,'Hiçbiri kendi altına düşmez');
bnAny('e275','🦊 Fotokapan Görüntüleme','N fotokapanın her biri nadir türü p olasılıkla çeker; en az bir fotokapan kayıt alır mı?','Fotokapan N',6,1,15,'Kayıt p',.45,'En az bir kayıt alınır');
mix2('e276','🌿 Doğal Orman Yenilenmesi','Parsellerin A oranı korunmuş alandır; korunmuşta tohum tutma P₁, diğerinde P₂; seçilen parsel yenilenir mi?','Korunmuş oran A',.7,'Korunmuşta p₁',.85,'Diğerinde p₂',.4,'Parsel doğal yenilenir');

/* 6) Sıfır Atık ve Döngüsel Ekonomi (e277-e286) */
bnTail('e277','♻️ Cam Şişe Geri Kazanımı','N cam şişenin her biri p olasılıkla sağlam geri dönüşür; en az K şişe kazanılır mı?','Şişe sayısı N',20,5,40,'Kazanım p',.82,'En az K şişe',16,'En az {K} şişe kazanılır');
bnMax('e278','🛍️ Tek Kullanımlık Azaltımı','N alışverişin her birinde p olasılıkla bez çanta unutulur; en çok K unutma olur mu?','Alışveriş N',12,3,25,'Unutma p',.18,'En çok K unutma',2,'En çok {K} unutma');
hyDist('e279','🔋 Elektronik Atık Ayıklama','Kutudaki N cihazın K tanesi tamir edilebilir; M cihaz incelenince kaçı tamire uygun çıkar?','Cihaz sayısı N',30,10,50,'Tamirlik K',12,'İncelenen M',6);
bnAll('e280','📦 İade Edilebilir Kutu Döngüsü','N kargo kutusunun her biri p olasılıkla sağlam iade edilir; tüm kutular döner mi?','Kutu sayısı N',8,2,16,'Sağlam iade p',.9,'Tüm kutular sağlam');
poTail('e281','🔧 Onarım Kafe Başvurusu','Saatte ortalama λ onarım eşyası gelir (Poisson); bir saatte en az K eşya gelir mi?','λ (eşya/saat)',4,.5,10,'En az K eşya',5,'En az {K} eşya gelir');
exLe('e282','🍎 Kompost Isınma Süresi','Kompost yığınının aktif sıcaklığa ulaşması ortalama L gündür (üstel); en çok T günde ulaşır mı?','Ortalama L (gün)',5,1,15,1,'Hedef T (gün)',7,1,20,1,'En çok {T} günde ısınır');
nmLe('e283','🗑️ Hane Başına Aylık Atık','Aylık atık miktarı Normal(μ, σ) kg’dır; sıfır atık sınırı H kg altında kalır mı?','Ortalama μ (kg)',18,5,40,1,'Sapma σ (kg)',4,1,12,1,'Sınır H (kg)',20,5,40,1,'Atık ≤ {H} kg');
hyAny('e284','🧪 Geri Dönüşüm Kalite Denetimi','N balyanın K tanesinde yabancı madde var; M balya açılınca en az bir sorunlu yakalanır mı?','Balya sayısı N',32,10,60,'Sorunlu K',4,'Açılan M',5,'En az bir sorun yakalanır');
unifRatio('e285','🔄 Yeniden Kullanım Oranı','Ürünün A parçası yeniden kullanılır, B parçası ham maddeye döner; rastgele parça yeniden mi kullanılır?','Yeniden kullanım A',7,1,15,1,'Ham madde B',3,1,15,1,'Parça yeniden kullanılır');
bnEq('e286','👕 Tekstil Tamir Atölyesi','N giysinin her biri p olasılıkla tamirle kurtulur; tam K giysi kurtulur mu?','Giysi sayısı N',10,3,20,'Kurtulma p',.7,'Tam K giysi',7,'Tam {K} giysi kurtulur');

/* 7) Temiz Su ve Hidroloji (e287-e296) */
bnTail('e287','💧 Akıllı Sulama Valfi','N sulama valfinin her biri p olasılıkla sızıntısız kapanır; en az K valf sızıntısız mı?','Valf sayısı N',14,4,30,'Sızıntısız p',.9,'En az K valf',12,'En az {K} valf sağlam');
nmTol('e288','🧪 İçme Suyu pH Dengesi','Arıtma çıkışı pH sapması Normal(0, σ) birimdir; güvenli ±tol aralığında kalır mı?','Sapma σ',.15,.05,.5,.05,'Tolerans ±tol',.3,.1,1,.1,'|pH sapması| ≤ {T}');
hyDist('e289','🚰 Musluk Filtresi Örneklemi','N filtrenin K tanesi karbon değişimi gerektiriyor; M filtreye bakılınca kaçı değişim ister?','Filtre sayısı N',26,8,45,'Değişim isteyen K',8,'Bakılan M',5);
poEq('e290','🌧️ Sağanak Taşkın Eşiği','On yılda ortalama λ aşırı yağış olayı yaşanır (Poisson); bu dönemde tam K olay olur mu?','λ (olay/10 yıl)',2,.5,6,'Tam K olay',2,'Tam {K} olay yaşanır');
exGe('e291','🌊 Yeraltı Su Kaynağı Akışı','Kuraklıkta kaynağın akış süresi ortalama L aydır (üstel); en az T ay akmaya devam eder mi?','Ortalama L (ay)',8,2,24,1,'Hedef T (ay)',6,1,24,1,'En az {T} ay akar');
bnNone('e292','🛡️ Su Şebekesi Sızıntı Tespiti','N mahalle hattının her birinde p olasılıkla kaçak vardır; hiçbir hatta kaçak çıkmaz mı?','Hat sayısı N',10,2,25,'Kaçak p',.06,'Şebeke tamamen sızıntısız');
par2('e293','⚙️ Çift Pompa Arıtma Tesisi','İki su pompasının arızasız çalışma olasılıkları P₁ ve P₂; su akışı en az biriyle sürer mi?','1. pompa p₁',.93,'2. pompa p₂',.91,'Su akışı kesilmez');
nmMean('e294','🔬 İletkenlik Laboratuvar Ölçümü','M bağımsız su ölçümü Normal(0, σ) µS/cm hatalıdır; ortalama hata ≤ tol kalır mı?','Ölçüm M',5,1,20,'Sapma σ',4,1,15,1,'Tolerans',3,.5,12,.5,'|Ortalama hata| ≤ {T}');
bnAny('e295','🛰️ Göl Kirlilik Uydu Tarama','N uydu geçişinin her biri alg patlamasını p olasılıkla saptar; en az bir geçişte saptanır mı?','Geçiş sayısı N',4,1,12,'Saptama p',.65,'En az bir geçiş saptar');
unifPick('e296','🏞️ Havza Koruma Alanı','N dere kolunun K tanesi mutlak koruma altındadır; seçilen kol koruma altında mı?','Dere kolu N',20,4,50,'Korunan K',9,'Dere kolu koruma altında');

/* 8) İklim Gözlemi ve Meteoroloji (e297-e306) */
bnWeek('e297','🌤️ Güneşli Hafta Tahmini','Haftanın her günü açık olma olasılığı p; haftada en az K gün açık hava olur mu?','Günlük açık hava p',.65,'En az açık gün K',5,'Haftada en az {K} açık gün');
run3('e298','❄️ Üst Üste Soğuk Cephe','N kış gününde her gün don olayının olasılığı p; art arda en az 3 don günü yaşanır mı?','Gün sayısı N',12,3,20,'Don olasılığı p',.4,'Art arda 3 don günü');
nmGe('e299','🌡️ Bahar Sıcaklık Eşiği','Gündüz sıcaklığı Normal(μ, σ) °C’dir; ekim için gerekli H °C eşiğine ulaşılır mı?','Ortalama μ (°C)',16,5,30,1,'Sapma σ (°C)',3,1,8,.5,'Eşik H (°C)',18,5,30,1,'Sıcaklık ≥ {H} °C');
poTail('e300','🌩️ Yaz Fırtınası Sayısı','Ayda ortalama λ elektrik fırtınası görülür (Poisson); bir ayda en az K fırtına olur mu?','λ (fırtına/ay)',3,.5,8,'En az K fırtına',4,'En az {K} fırtına');
exLe('e301','🌫️ Sis Dağılma Süresi','Sabah sisinin dağılma süresi ortalama L saattir (üstel); en çok T saatte görüş açılır mı?','Ortalama L (saat)',2,.5,6,.5,'Hedef T (saat)',2.5,.5,8,.5,'En çok {T} saatte açılır');
hyDist('e302','🎈 Meteoroloji Balonu Kalibrasyonu','N hava balonunun K tanesi ozon sensörlü; M balon salınınca kaçı ozon sensörlü olur?','Balon sayısı N',24,8,45,'Ozon sensörlü K',7,'Salınan M',5);
agr2('e303','🌦️ İki İklim Modeli Uyumu','İki bağımsız tahmin modeli yağışı P₁ ve P₂ olasılıkla doğru tahmin eder; aynı tahminde birleşirler mi?','Model 1 başarısı',.82,'Model 2 başarısı',.78,'İki model aynı tahminde');
bnMax('e304','🌪️ Rüzgâr Uyarı Günleri','N günün her birinde fırtına uyarısı olasılığı p; en çok K gün uyarı verilir mi?','Gün sayısı N',15,5,30,'Uyarı olasılığı p',.12,'En çok K uyarı',2,'En çok {K} gün uyarı');
nmTol('e305','🧭 Barometre Basınç Sapması','Hava basıncı ölçüm hatası Normal(0, σ) hPa’dır; hata ±tol hPa içinde kalır mı?','Sapma σ (hPa)',1.5,.3,5,.2,'Tolerans (hPa)',2,.5,8,.5,'|Hata| ≤ {T} hPa');
geEq('e306','🌈 İlk Gökkuşağı Gözlemi','Her yağmurlu ikindide gökkuşağı görme olasılığı p; ilk gökkuşağı tam K. günde mi görülür?','Görülme p',.2,'Hedef gün K',4,12,'İlk gökkuşağı {K}. günde');

/* 9) Sürdürülebilir Tarım ve Gıda Güvenliği (e307-e316) */
bnTail('e307','🌾 Kuraklığa Dayanıklı Buğday','N tarla parselinin her biri p olasılıkla yüksek verim verir; en az K parsel verimli mi?','Parsel sayısı N',15,4,30,'Yüksek verim p',.75,'En az verimli K',11,'En az {K} parsel verimli');
hyAll('e308','🍅 Organik Sertifika Denetimi','N ürün kasasının K tanesi sertifikalı organik; M kasa seçilince hepsi sertifikalı çıkar mı?','Kasa sayısı N',20,6,40,'Organik K',15,'Seçilen M',4,'Hepsi sertifikalı çıkar');
mix2('e309','🌱 Damla Sulama Tasarrufu','Bahçelerin A oranı damla sulamalıdır; damla sulamada hedef tutturma P₁, salma sulamada P₂; rastgele bahçe hedefi tutturur mu?','Damla sulama A',.65,'Damla başarı p₁',.9,'Salma başarı p₂',.45,'Su tasarrufu sağlanır');
poMax('e310','🐛 Doğal Zararlı Kontrolü','Dönüm başına ortalama λ zararlı odak görülür (Poisson); organik eşik en çok K odak mıdır?','λ (odak/dönüm)',2,.5,7,'Eşik K',3,'En çok {K} odak');
exLe('e311','❄️ Soğuk Depo Soğutma Hızı','Hasat sonrası ürünün 4°C’ye inmesi ortalama L saattir (üstel); en çok T saatte soğur mu?','Ortalama L (saat)',3,.5,10,.5,'Sınır T (saat)',4,1,12,1,'En çok {T} saatte soğur');
nmGe('e312','🥖 Tahıl Protein Oranı','Hasat protein oranı Normal(μ, σ) %’dir; ekmeklik kalite sınırı H % aşılır mı?','Ortalama μ (%)',12.5,8,16,.5,'Sapma σ (%)',1.1,.3,3,.1,'Kalite eşiği H (%)',12,8,16,.5,'Protein ≥ %{H}');
hyDist('e313','🫘 Yerel Ata Tohumu Kasası','N kavanoz tohumun K tanesi ata tohumu; M kavanoz seçilince kaçı ata tohumu çıkar?','Kavanoz N',30,10,50,'Ata tohumu K',12,'Seçilen M',6);
bnNone('e314','🧪 Pestisit Kalıntı Testi','N ürün partisinin her birinde p olasılıkla kalıntı saptanır; hiçbir partide kalıntı çıkmaz mı?','Parti sayısı N',12,3,25,'Kalıntı p',.03,'Tüm partiler temiz');
bnEq('e315','🌿 Sera Havalandırma Otomasyonu','N seranın her biri p olasılıkla otomatik açılır; tam K sera açılır mı?','Sera sayısı N',8,2,16,'Açılma p',.85,'Tam K sera',7,'Tam {K} sera açılır');
nmTol('e316','⚖️ Gıda Ambalaj Gramajı','Ambalaj ağırlık sapması Normal(0, σ) gramdır; adil etiket ±tol gram içinde kalır mı?','Sapma σ (g)',4,1,12,1,'Tolerans (g)',6,1,20,1,'|Sapma| ≤ {T} g');

/* 10) Tozlaşma ve Toprak Sağlığı (e317-e326) */
bnTail('e317','🐝 Kovan Kışı Atlama','N arı kovanının her biri p olasılıkla kışı sağlıklı atlatır; en az K kovan yaşar mı?','Kovan sayısı N',16,4,30,'Sağkalım p',.85,'En az K kovan',13,'En az {K} kovan yaşar');
bnAny('e318','🪱 Toprak Solucanı Örneklemesi','N toprak örneğinin her birinde p olasılıkla canlı solucan bulunur; en az bir örnekte bulunur mu?','Örnek N',8,2,20,'Bulunma p',.55,'En az bir örnekte bulunur');
hyAny('e319','🌱 Azot Bağlayıcı Baklagil','N bitkinin K tanesi kök yumrulu; M bitki incelenince en az birinde azot yumrusu görülür mü?','Bitki N',25,8,50,'Yumrulu K',7,'İncelenen M',5,'En az bir yumrulu bitki');
nmGe('e320','🍂 Toprak Organik Madde','Parsel organik madde oranı Normal(μ, σ) %’dir; verimli eşik H % üzerinde mi?','Ortalama μ (%)',3.4,1,6,.2,'Sapma σ (%)',.7,.2,2,.1,'Eşik H (%)',3,1,6,.2,'Organik madde ≥ %{H}');
poTail('e321','🦋 Kelebek Tozlayıcı Ziyareti','Saatte ortalama λ kelebek çiçeğe konar (Poisson); bir saatte en az K ziyaret olur mu?','λ (ziyaret/saat)',5,1,10,'En az K ziyaret',6,'En az {K} ziyaret');
exGe('e322','🌧️ Toprak Nem Tutma Süresi','Malçlı toprağın nemli kalma süresi ortalama L gündür (üstel); en az T gün nemli kalır mı?','Ortalama L (gün)',9,2,25,1,'Hedef T (gün)',7,1,20,1,'En az {T} gün nemli');
hyDist('e323','🌻 Kır Çiçeği Şeridi Tohumu','N tohumun K tanesi nektarlı kır çiçeği; M tohum ekilince kaçı nektarlı olur?','Tohum N',30,10,50,'Nektarlı K',14,'Ekilen M',6);
bnMax('e324','🌵 Erozyon Rüzgâr Kaybı','N terasın her birinde p olasılıkla toprak kaybı görülür; en çok K terasta kayıp olur mu?','Teras sayısı N',12,3,25,'Kayıp p',.1,'En çok K teras',1,'En çok {K} terasta kayıp');
ser2('e325','🌾 Yağmur ve Tozlaşma Uyumu','Yeterli bahar yağışı P₁ ve aktif tozlaşma P₂ bağımsızdır; ikisi de gerçekleşip iyi rekolte gelir mi?','Yağış olasılığı p₁',.8,'Tozlaşma p₂',.85,'İyi rekolte sağlanır');
nmMean('e326','🔬 Toprak pH Ölçüm Ortalaması','M toprak noktası ölçümü Normal(0, σ) pH hatalıdır; ortalama hata ≤ tol kalır mı?','Nokta sayısı M',6,1,20,'Sapma σ',.3,.05,.8,.05,'Tolerans',.2,.05,.6,.05,'|Ortalama hata| ≤ {T}');

/* 11) Yaban Hayatı Koruma ve Barınaklar (e327-e336) */
bnTail('e327','🐾 Barınak Sahiplendirme Hedefi','N sahiplendirme adayının her biri p olasılıkla kalıcı yuva bulur; en az K hayvan yuvalanır mı?','Aday sayısı N',15,4,30,'Yuvalanma p',.6,'En az K yuva',9,'En az {K} hayvan yuvalanır');
hyDist('e328','🩺 Veteriner Aşı Kartı','Barınaktaki N hayvanın K tanesi aşısını tamamlamış; M hayvan seçilince kaçı tam aşılı çıkar?','Hayvan N',28,8,50,'Tam aşılı K',20,'Seçilen M',6);
poEq('e329','🦌 Ekolojik Köprü Geçişi','Gecede ortalama λ yaban hayvanı köprüyü kullanır (Poisson); bir gecede tam K geçiş olur mu?','λ (geçiş/gece)',4,.5,9,'Tam K geçiş',4,'Tam {K} geçiş olur');
exLe('e330','🦅 Yaralı Kuş Rehabilitasyonu','Tedavi edilen kuşun doğaya dönüş süresi ortalama L haftadır (üstel); en çok T haftada döner mi?','Ortalama L (hafta)',4,1,12,1,'Hedef T (hafta)',5,1,16,1,'En çok {T} haftada döner');
bnAll('e331','🐢 Yumurtlama Sahili Koruması','N gönüllü nöbetinin her biri p olasılıkla eksiksiz tutulur; tüm sahil kesintisiz korunur mu?','Nöbet sayısı N',7,2,14,'Tam katılım p',.9,'Tüm nöbetler tam');
hyAny('e332','🔍 Mikroçip Tarama Denetimi','N kayıp dosttan K tanesi mikroçipli; M tanesi taranınca en az birinin ailesi bulunur mu?','Kayıp dost N',20,6,40,'Mikroçipli K',9,'Taranan M',4,'En az bir aile bulunur');
bnNone('e333','🚧 Otoyol Çit Güvenliği','N koruma çitinin her birinde p olasılıkla açıklık oluşur; tüm çit hattı sağlam kalır mı?','Bölüm sayısı N',15,3,30,'Açıklık p',.03,'Tüm hat sağlam');
nmGe('e334','🐻 Kış Uykusu Öncesi Ağırlık','Yaban hayvanı kütlesi Normal(μ, σ) kg’dır; kışı geçirme eşiği H kg aşılır mı?','Ortalama μ (kg)',140,80,250,5,'Sapma σ (kg)',18,5,40,5,'Eşik H (kg)',130,80,250,5,'Kütle ≥ {H} kg');
par2('e335','📡 GPS Tasma Sinyal İletimi','İki bağımsız uydu alıcısının sinyal yakalama olasılıkları P₁ ve P₂; en az biri sinyal alır mı?','Alıcı 1 olasılığı',.9,'Alıcı 2 olasılığı',.85,'Konum sinyali alınır');
geEq('e336','🔭 İlk Nadir Tür Kaydı','Her saha gezisinde nadir kuşu görme olasılığı p; ilk kayıt tam K. gezide mi alınır?','Görülme p',.25,'Hedef gezi K',3,12,'İlk kayıt {K}. gezide');

/* 12) Afet Hazırlığı ve Erken Uyarı (e337-e346) */
par2('e337','🚨 Çift Siren Erken Uyarı','İki bağımsız erken uyarı sireninin çalışma olasılıkları P₁ ve P₂; en az biri çalar mı?','1. siren güvenilirliği',.95,'2. siren güvenilirliği',.92,'En az bir siren çalar');
bnTail('e338','🎒 Okul Deprem Çantası','N sınıfın her birinde p olasılıkla acil durum çantası tamdır; en az K sınıf hazır mı?','Sınıf sayısı N',20,5,35,'Hazır olma p',.88,'En az K sınıf',17,'En az {K} sınıf hazır');
exLe('e339','📲 Erken Uyarı Bildirim Hızı','Deprem P-dalgası uyarı iletimi ortalama L saniyedir (üstel); en çok T saniyede telefona ulaşır mı?','Ortalama L (sn)',1.5,.5,5,.5,'Hedef T (sn)',2,.5,8,.5,'En çok {T} sn içinde ulaşır');
hyDist('e340','🔦 Acil Aydınlatma Kontrolü','N koridor lambasının K tanesi yedek akülü; M lamba kontrol edilince kaçı yedek akülü çıkar?','Lamba N',30,10,50,'Akülü K',18,'Kontrol M',6);
bnAll('e341','🧱 Toplanma Alanı Tabelası','N mahalle toplanma alanının her biri p olasılıkla aydınlatmalıdır; tamamı aydınlatmalı mı?','Alan sayısı N',10,2,20,'Aydınlatma p',.9,'Tamamı aydınlatmalı');
kCheck3('e342','🌊 Tsunami Şamandıra Ağı','Her ölçüm katmanı dalga anomalisini p olasılıkla doğrular (3 katman); N uyarının hepsi doğrulanır mı?','Katman p',.8,'Uyarı sayısı N',4,'Tüm uyarılar doğrulanır');
nmLe('e343','🏢 Tahliye Süresi Hedefi','Okul binası tahliye süresi Normal(μ, σ) saniyedir; hedef süre H saniyenin altında kalır mı?','Ortalama μ (sn)',95,40,180,5,'Sapma σ (sn)',15,5,40,5,'Hedef H (sn)',110,40,180,5,'Tahliye ≤ {H} sn');
poMax('e344','📡 İletişim Rölesi Yük Testi','Dakikada ortalama λ acil çağrı gelir (Poisson); röle kapasitesi en çok K çağrıda kalır mı?','λ (çağrı/dk)',4,1,10,'Kapasite K',6,'En çok {K} çağrı');
bnAny('e345','🩺 İlk Yardım Gönüllüsü','N komşunun her biri p olasılıkla temel ilkyardım sertifikalıdır; en az biri sertifikalı mı?','Komşu sayısı N',8,2,20,'Sertifika p',.3,'En az bir ilkyardımcı var');
noOverlap('e346','🚁 Helikopter İniş Pisti','İki yardım uçağı 1 saat içinde bağımsız zaman seçer, her biri d saat pisti kullanır; çakışmazlar mı?','Kullanım süresi d',.2,'Pistler çakışmaz');

/* 13) Koruyucu Sağlık ve Tanı Güvenilirliği (e347-e356) */
mix2('e347','🩺 İki Aşamalı Tarama Sonucu','Toplumda durum yaygınlığı A, duyarlılık P₁, yanlış pozitif P₂; rastgele tarama pozitif çıkar mı?','Yaygınlık A',.08,'Duyarlılık P₁',.94,'Yanlış pozitif P₂',.04,'Tarama pozitif çıkar');
agr2('e348','🩻 İki Radyolog Uzlaşısı','İki radyolog görüntüyü P₁ ve P₂ olasılıkla doğru yorumlar; ikisi aynı karara varır mı?','1. uzman P₁',.92,'2. uzman P₂',.89,'İki uzman uzlaşır');
bnTail('e349','🦷 Diş Sağlığı Kontrolü','N öğrencinin her biri p olasılıkla 6 aylık kontrolünü yaptırır; en az K öğrenci düzenli mi?','Öğrenci N',20,5,35,'Kontrol p',.7,'En az K öğrenci',14,'En az {K} öğrenci düzenli');
hyDist('e350','🧪 Kan Bankası Stok Seçimi','N ünitenin K tanesi 0 Rh− acil stok; M ünite kontrol edilince kaçı 0 Rh− çıkar?','Ünite sayısı N',32,10,60,'0 Rh− stok K',7,'Kontrol M',6);
nmTol('e351','🌡️ Dijital Ateşölçer Hassasiyeti','Ölçüm hatası Normal(0, σ) °C’dir; klinik tolerans ±tol °C içinde kalır mı?','Sapma σ (°C)',.15,.05,.5,.05,'Tolerans (°C)',.3,.1,1,.1,'|Hata| ≤ {T} °C');
bnMax('e352','🏥 Hastane Enfeksiyon Kontrolü','N servisin her birinde p olasılıkla ek sterilizasyon gerekir; en çok K serviste gerekir mi?','Servis N',12,3,24,'Gerekme p',.1,'En çok K servis',2,'En çok {K} servis');
exLe('e353','🧬 Hızlı Laboratuvar Sonucu','Numune analiz süresi ortalama L dakikadır (üstel); en çok T dakikada sonuç çıkar mı?','Ortalama L (dk)',15,5,45,5,'Hedef T (dk)',20,5,60,5,'En çok {T} dk sürer');
par2('e354','💓 Nabız Oksimetre Yedekliliği','İki bağımsız sensörün okuma başarısı P₁ ve P₂; en az biri doğru okuma verir mi?','Sensör 1 başarısı',.94,'Sensör 2 başarısı',.91,'En az bir sensör okur');
bnNone('e355','🧼 Steril Alet Paketi','N cerrahi paketin her birinde p olasılıkla mühür hasarı olur; tüm paketler tam steril kalır mı?','Paket N',15,3,30,'Hasar p',.02,'Tüm paketler tam steril');
geEq('e356','🩸 İlk Tam Eşleşen Doku','Her aday vericide uyum olasılığı p; ilk tam eşleşme tam K. adayda mı bulunur?','Uyum p',.2,'Sıra K',4,15,'İlk uyum {K}. adayda');

/* 14) Acil Müdahale ve İlkyardım Lojistiği (e357-e366) */
exLe('e357','🚑 Şehir İçi Ambulans Hızı','Acil müdahale süresi ortalama L dakikadır (üstel); en çok T dakikada olay yerine ulaşılır mı?','Ortalama L (dk)',7,2,20,1,'Hedef T (dk)',9,2,25,1,'En çok {T} dk ulaşım');
poTail('e358','📞 112 Çağrı Merkezi Akışı','Dakikada ortalama λ acil çağrı gelir (Poisson); bir dakikada en az K çağrı gelir mi?','λ (çağrı/dk)',3.5,.5,9,'En az K çağrı',4,'En az {K} çağrı');
hyAny('e359','🧰 OED (Defibrilatör) Hazırlığı','N istasyondan K tanesinin pili yeni değiştirilmiş; M istasyon seçilince en az biri yeni pilli mi?','İstasyon N',24,8,45,'Yeni pilli K',8,'Seçilen M',4,'En az biri yeni pilli');
bnTail('e360','🩹 İlkyardım Ekibi Hazırlığı','N personelin her biri p olasılıkla yıllık tatbikatı tamamlamıştır; en az K personel hazır mı?','Personel N',16,4,30,'Tamamlama p',.88,'En az K personel',14,'En az {K} personel hazır');
par2('e361','📻 Acil Telsiz Çift Kanal','Ana ve yedek telsiz kanallarının erişim olasılıkları P₁ ve P₂; iletişim en az birinde kurulur mu?','Ana kanal p₁',.93,'Yedek kanal p₂',.89,'İletişim kurulur');
nmLe('e362','🚁 Medikal Drone Uçuş Süresi','Acil ilaç taşıma süresi Normal(μ, σ) dakikadır; hedef H dakikanın altında kalır mı?','Ortalama μ (dk)',8,3,20,1,'Sapma σ (dk)',1.5,.5,5,.5,'Hedef H (dk)',10,3,25,1,'Süre ≤ {H} dk');
bnAll('e363','🚒 İtfaiye Ekipman Kontrolü','N ekipman parçasının her biri p olasılıkla kullanıma hazırdır; tüm ekipman hazır mı?','Parça sayısı N',10,2,20,'Hazır olma p',.96,'Tüm ekipman hazır');
unifRatio('e364','🚦 Acil Geçiş Önceliği','Kavşak döngüsünün A saniyesinde akıllı öncelik açık, B saniyesinde kapalı; ambulans gelince açık mı?','Açık süre A',45,10,90,5,'Kapalı süre B',15,5,60,5,'Öncelik sinyali açık');
bnEq('e365','🏥 Acil Yatak Kapasitesi','N ek yatağın her biri p olasılıkla acil hazırlıkta boş tutulur; tam K yatak boş kalır mı?','Ek yatak N',10,2,20,'Boş kalma p',.75,'Tam K yatak',8,'Tam {K} yatak boş');
noAdj2('e366','🩺 Çift Vardiya Dinlenme','N nöbet gününde yoğun vardiya olasılığı p; art arda iki yoğun vardiya yaşanmaz mı?','Gün sayısı N',12,3,25,'Yoğunluk p',.25,'Art arda iki yoğun vardiya yok');

/* 15) Genetik, Biyoinformatik ve Hücre Biyolojisi (e367-e376) */
bnTail('e367','🧬 PCR Çoğaltma Başarısı','N kuyucuğun her birinde p olasılıkla temiz DNA bandı oluşur; en az K kuyucuk başarılı mı?','Kuyucuk N',16,4,30,'Başarı p',.85,'En az K başarılı',13,'En az {K} kuyucuk başarılı');
bnNone('e368','🔬 Sekans Okuma Hatası','N baz okumasının her birinde p olasılıkla okuma hatası oluşur; dizi tamamen hatasız okunur mu?','Baz sayısı N',25,5,50,'Baz hatası p',.02,'Dizi tamamen hatasız');
hyDist('e369','🧪 Gen Kütüphanesi Taraması','N klonun K tanesi hedef geni taşır; M klon seçilince kaçında hedef gen bulunur?','Klon sayısı N',30,10,50,'Hedef gen K',9,'Seçilen M',6);
poEq('e370','🧫 Hücre Bölünme Olayı','Saatte ortalama λ mitoz olayı gözlenir (Poisson); bir saatte tam K bölünme olur mu?','λ (bölünme/saat)',3,.5,8,'Tam K bölünme',3,'Tam {K} bölünme');
nbEq('e371','🔍 R. Hedef Diziyi Bulma','Her taramada eşleşme olasılığı p; R. hedef dizi tam K. taramada mı bulunur?','Eşleşme p',.3,'Hedef R',3,'Sıra K',8,'{R}. eşleşme {K}. taramada');
nmTol('e372','⚖️ Mikropipet Hacim Doğruluğu','Pipet hacim sapması Normal(0, σ) µL’dir; sapma ±tol µL içinde kalır mı?','Sapma σ (µL)',.4,.1,1.5,.1,'Tolerans (µL)',.7,.2,2,.1,'|Sapma| ≤ {T} µL');
bnEq('e373','🧬 Çekinik Özellik Taşıyıcısı','Her çocuğun taşıyıcı olma olasılığı p; N kişilik ailede tam K kişi taşıyıcı olur mu?','Birey sayısı N',6,2,15,'Taşıyıcı p',.5,'Tam K taşıyıcı',3,'Tam {K} taşıyıcı');
ser2('e374','🔬 Çift Enzim Kesimi','İki restriksiyon enziminin kesim başarısı P₁ ve P₂; DNA parçası ikisiyle de doğru kesilir mi?','1. enzim p₁',.9,'2. enzim p₂',.88,'Çift kesim başarılı');
unifPick('e375','🧪 Kromozom Bölgesi Seçimi','N gen lokusunun K tanesi düzenleyici bölgededir; rastgele lokus düzenleyici bölgede mi?','Lokus N',40,10,80,'Düzenleyici K',12,'Düzenleyici bölgede');
equalBin('e376','🧫 İki Kültür Kabı Eşitliği','İki kültürde N’er hücre p olasılıkla koloni kurar; iki kapta eşit sayıda koloni oluşur mu?','Hücre N',12,3,25,'Koloni p',.7,'Eşit koloni oluşur');

/* 16) Beslenme Bilimi ve Günlük Sağlık (e377-e386) */
bnWeek('e377','🥗 Günlük Sebze-Meyve Hedefi','Her gün 5 porsiyon hedefini tutturma olasılığı p; haftada en az K gün hedef tutar mı?','Günlük tutturma p',.7,'En az K gün',5,'Haftada en az {K} gün');
nmGe('e378','💧 Günlük Su Tüketim Hedefi','Günlük su alımı Normal(μ, σ) litredir; önerilen H litre eşiğine ulaşılır mı?','Ortalama μ (L)',2.1,1,3.5,.1,'Sapma σ (L)',.4,.1,1,.1,'Hedef H (L)',2,1,3.5,.1,'Su ≥ {H} L');
nmTol('e379','🧂 Sodyum Dengesi Sapması','Günlük tuz alımının öneriden sapması Normal(0, σ) gramdır; ±tol g aralığında kalır mı?','Sapma σ (g)',.8,.2,2,.1,'Tolerans (g)',1.2,.2,3,.2,'|Sapma| ≤ {T} g');
hyDist('e380','🧺 Okul Kantini Sağlıklı Raf','Raftaki N ürünün K tanesi düşük şekerli tam tahıl; M ürün seçilince kaçı sağlıklı çıkar?','Ürün sayısı N',25,8,45,'Sağlıklı K',15,'Seçilen M',5);
bnTail('e381','🥛 Kalsiyum ve D Vitamini Uyumu','N öğrencinin her biri p olasılıkla dengeli kahvaltı yapar; en az K öğrenci dengeli mi?','Öğrenci N',20,5,35,'Kahvaltı p',.75,'En az K öğrenci',15,'En az {K} öğrenci dengeli');
exGe('e382','🚶 Yürüyüş Sonrası Nabız Toparlanması','Nabzın normale dönüşü ortalama L dakikadır (üstel); dinlenme en az T dakika sürer mi?','Ortalama L (dk)',4,1,12,1,'Süre T (dk)',3,1,15,1,'En az {T} dk sürer');
mix2('e383','🏷️ Etiket Okuma Alışkanlığı','Tüketicilerin A oranı besin tablosuna bakar; bakanların P₁’i, diğerlerinin P₂’si dengeli ürün seçer; ürün dengeli mi?','Etiket okuma A',.55,'Okuyanda p₁',.85,'Diğerinde p₂',.35,'Dengeli ürün seçilir');
bnMax('e384','🍬 Haftalık Şeker Sınırı','N günün her birinde p olasılıkla şeker sınırı aşılır; en çok K gün aşım olur mu?','Gün sayısı N',14,5,30,'Aşım p',.15,'En çok K gün',2,'En çok {K} gün aşım');
nmMean('e385','🧪 Gıda Demir Ölçüm Ortalaması','M laboratuvar ölçümü Normal(0, σ) mg hatalıdır; ortalama hata ≤ tol mg mı?','Ölçüm M',5,1,20,'Sapma σ (mg)',.5,.1,2,.1,'Tolerans (mg)',.4,.1,1.5,.1,'|Ortalama hata| ≤ {T}');
hyAll('e386','🍎 Taze Meyve Sepeti','N meyvenin K tanesi tam olgun; M meyve seçilince hepsi tam olgun çıkar mı?','Meyve N',20,6,35,'Tam olgun K',14,'Seçilen M',4,'Hepsi tam olgun');

/* 17) Aşı Lojistiği ve Soğuk Zincir (e387-e396) */
nmTol('e387','❄️ Soğuk Zincir Dolap Sıcaklığı','Aşı dolabı hedeften Normal(0, σ) °C sapar; ±tol °C sınırında korunur mu?','Sapma σ (°C)',.6,.1,2,.1,'Tolerans (°C)',1.5,.5,3,.5,'|Sapma| ≤ {T} °C');
bnAll('e388','🚚 Bölgesel Dağıtım Zinciri','N aktarma noktasının her biri p olasılıkla sıcaklık kaydını korur; tüm zincir sağlam mı?','Aktarma N',6,2,12,'Koruma p',.96,'Tüm zincir sağlam');
hyAny('e389','🔬 Flakon Etiket Kontrolü','N kutudan K tanesinde barkod baskısı silik; M kutu denetlenince en az bir silik yakalanır mı?','Kutu sayısı N',30,10,60,'Silik K',3,'Denetlenen M',6,'En az bir silik yakalanır');
bnTail('e390','💉 Randevu Katılım Oranı','N randevulu kişinin her biri p olasılıkla zamanında gelir; en az K kişi gelir mi?','Randevu N',20,5,35,'Katılım p',.88,'En az K kişi',17,'En az {K} kişi gelir');
par2('e391','🔌 Aşı Dolabı Çift Jeneratör','Ana ve yedek güç kaynağının çalışma olasılıkları P₁ ve P₂; soğutma kesintisiz sürer mi?','Ana güç p₁',.96,'Yedek güç p₂',.94,'Soğutma kesilmez');
exLe('e392','⏱️ Buz Aküsü Değişim Süresi','Aktarma ekibinin soğutucuyu değiştirme süresi ortalama L dk’dır (üstel); en çok T dk’da biter mi?','Ortalama L (dk)',5,1,15,1,'Sınır T (dk)',8,2,20,1,'En çok {T} dk sürer');
hyDist('e393','📦 Termo-Kutu Sensör Dağıtımı','N kutunun K tanesinde anlık GPS ısı ölçeri var; M kutu seçilince kaçı GPS’li çıkar?','Kutu N',24,8,45,'GPS’li K',10,'Seçilen M',6);
bnNone('e394','🧊 Sıcaklık İhlali Önleme','N sevkiyatın her birinde p olasılıkla termal alarm çalar; hiçbir sevkiyatta alarm çalmaz mı?','Sevkiyat N',15,3,30,'Alarm p',.02,'Tüm sevkiyatlar güvenli');
kCheck3('e395','📋 Üçlü Lot Doğrulaması','Her doğrulama adımı hatalı lotu p olasılıkla yakalar (3 adım); N hatalı lotun tamamı yakalanır mı?','Adım başarısı p',.75,'Lot sayısı N',4,'Tüm hatalar yakalanır');
poMax('e396','🏥 Günlük Aşılama Merkezi Yoğunluğu','Saatte ortalama λ beklenmedik başvuru gelir (Poisson); saatte en çok K ekstra kişi gelir mi?','λ (kişi/saat)',3,.5,8,'Kapasite K',5,'En çok {K} ekstra kişi');

/* 18) Biyomedikal Sensörler ve Cihaz Güvenliği (e397-e406) */
par2('e397','🩺 EKG Elektrot Yedekliliği','İki bağımsız göğüs elektrodunun temiz sinyal olasılığı P₁ ve P₂; en az biri temiz sinyal verir mi?','Elektrot 1 p₁',.92,'Elektrot 2 p₂',.9,'En az bir temiz sinyal');
nmTol('e398','🩸 Glikoz Sensörü Hassasiyeti','Ölçüm sapması Normal(0, σ) mg/dL’dir; klinik doğruluk ±tol içinde kalır mı?','Sapma σ',5,1,15,1,'Tolerans',10,2,25,1,'|Sapma| ≤ {T} mg/dL');
bnTail('e399','🔋 İnsülin Pompası Pil Ömrü','N pil modülünün her biri p olasılıkla tam döngüyü çıkarır; en az K modül sorunsuz mu?','Modül N',12,3,25,'Başarı p',.92,'En az K modül',11,'En az {K} modül sorunsuz');
hyDist('e400','🔌 Hastane Cihaz Kalibrasyonu','Servisteki N cihazın K tanesi kalibrasyon bekliyor; M cihaz seçilince kaçı kalibrasyon ister?','Cihaz N',30,10,50,'Bekleyen K',8,'Seçilen M',5);
exGe('e401','⌚ Giyilebilir Sensör Şarj Süresi','Sensörün tek şarjla çalışma süresi ortalama L gündür (üstel); en az T gün dayanır mı?','Ortalama L (gün)',7,2,20,1,'Hedef T (gün)',5,1,18,1,'En az {T} gün dayanır');
bnNone('e402','🛡️ Tıbbi Alarm Yanlış Susturma','N cihazın her birinde p olasılıkla yanlış uyarı oluşur; hiçbirinde yanlış uyarı çıkmaz mı?','Cihaz N',10,2,25,'Yanlış uyarı p',.04,'Hiç yanlış uyarı yok');
nmMean('e403','💓 Tansiyon Ortalama Ölçümü','M ardışık ölçüm Normal(0, σ) mmHg sapmalıdır; ortalamanın |sapması| ≤ tol kalır mı?','Ölçüm M',3,1,10,'Sapma σ (mmHg)',4,1,12,1,'Tolerans',3,1,10,.5,'|Ortalama sapma| ≤ {T}');
agr2('e404','🤖 Tanı Yazılımı ve Hekim Uyumu','Yazılım P₁, hekim P₂ olasılıkla doğru karar verir; aynı tanıda uzlaşırlar mı?','Yazılım P₁',.91,'Hekim P₂',.94,'Aynı tanıda uzlaşırlar');
poTail('e405','📡 Telemetri Veri Paketi','Dakikada ortalama λ kalp ritmi paketi iletilir (Poisson); dakikada en az K paket gelir mi?','λ (paket/dk)',6,1,12,'En az K paket',5,'En az {K} paket');
ser2('e406','🔬 Sterilizasyon ve Mühür Uyumu','Otoklav döngüsü P₁ ve paket mührü P₂ bağımsızdır; alet tam güvenli çıkar mı?','Otoklav p₁',.97,'Mühür p₂',.96,'Alet tam güvenli');

/* 19) Şifreleme ve Parola Dayanıklılığı (e407-e416) */
bnTail('e407','🔐 Çok Karakterli Parola Karmaşıklığı','N karakterli rastgele parolada her karakter p olasılıkla özel simgedir; en az K simge olur mu?','Uzunluk N',12,4,24,'Simge oranı p',.3,'En az simge K',3,'En az {K} simge içerir');
bnAll('e408','🔑 Donanım Anahtarı Doğrulaması','N giriş oturumunun her biri p olasılıkla donanım anahtarıyla doğrulanır; hepsi doğrulanır mı?','Oturum N',8,2,16,'Doğrulama p',.94,'Tüm oturumlar doğrulanır');
samePick('e409','🎲 Kriptografik Çakışma Testi','İki bağımsız kısa özet 1…N değerlerinden eşit olasılıkla seçilir; rastgele çakışma olur mu?','Alan büyüklüğü N',20,4,100,'İki özet çakışır');
diffPick('e410','🔄 Farklı Oturum Anahtarı','İki ayrı bağlantı 1…N havuzundan bağımsız anahtar seçer; farklı anahtarlar alırlar mı?','Anahtar havuzu N',16,2,50,'Farklı anahtar seçilir');
bday('e411','🧩 Özet (Hash) Doğum Günü Çakışması','M kova içine rastgele N anahtar atılır; en az iki anahtar aynı kovaya düşer mi?','Kova sayısı M',36,10,100,'Anahtar N',8,2,25,'En az bir çakışma olur');
exGe('e412','⏳ Oturum Anahtarı Geçerliliği','Güvenli anahtar yenileme aralığı ortalama L saattir (üstel); en az T saat geçerli kalır mı?','Ortalama L (saat)',6,1,24,1,'Süre T (saat)',8,1,24,1,'En az {T} saat geçerli');
kCheck3('e413','🛡️ Üç Katmanlı Kimlik Doğrulama','Her doğrulama katmanı sahte girişi p olasılıkla reddeder (3 katman); N saldırının hepsi reddedilir mi?','Katman gücü p',.85,'Deneme N',5,'Tüm sahte girişler reddedilir');
hyDist('e414','🔌 Güvenlik Tokeni Envanteri','N güvenlik anahtarının K tanesi FIDO2 uyumlu; M anahtar seçilince kaçı FIDO2 uyumlu çıkar?','Anahtar N',24,8,45,'FIDO2 uyumlu K',15,'Seçilen M',6);
bnNone('e415','🔑 Tek Kullanımlık Kod Çakışması','N üretilen kodun her birinde p olasılıkla eski kodla çakışma riski vardır; hiç çakışma olmaz mı?','Kod sayısı N',20,5,40,'Risk p',.02,'Hiç çakışma olmaz');
par2('e416','🔒 İki Faktörlü Yedek Kanal','SMS ve uygulama doğrulama kanallarının erişim olasılığı P₁ ve P₂; en az biri ulaşır mı?','Uygulama p₁',.96,'Yedek kanal p₂',.9,'En az bir kanal ulaşır');

/* 20) Siber Hijyen ve Oltalama Kalkanı (e417-e426) */
bnTail('e417','📧 Oltalama Farkındalık Eğitimi','N çalışanın her biri p olasılıkla simüle oltalama postasını raporlar; en az K çalışan raporlar mı?','Çalışan N',20,5,40,'Raporlama p',.8,'En az K rapor',16,'En az {K} çalışan raporlar');
bnMax('e418','🔗 Şüpheli Bağlantı Tıklama Sınırı','N kişinin her biri p olasılıkla şüpheli linke tıklar; en çok K kişi tıklar mı?','Kişi N',20,5,40,'Tıklama p',.08,'En çok K tıklama',2,'En çok {K} tıklama');
hyAny('e419','🔍 Yazılım Güncelleme Denetimi','N bilgisayardan K tanesinin yaması eksik; M bilgisayar kontrol edilince en az bir eksik bulunur mu?','Bilgisayar N',30,10,60,'Eksikli K',4,'Kontrol edilen M',6,'En az bir eksik bulunur');
poMax('e420','🛡️ Güvenlik Duvarı Uyarı Sayısı','Saatte ortalama λ şüpheli tarama engellenir (Poisson); bir saatte en çok K tarama olur mu?','λ (tarama/saat)',3,.5,8,'Eşik K',5,'En çok {K} tarama');
exLe('e421','⚡ Zararlı Dosya Karantina Hızı','Antivirüsün dosyayı karantinaya alma süresi ortalama L ms’dir (üstel); en çok T ms’de kilitler mi?','Ortalama L (ms)',80,20,300,10,'Sınır T (ms)',120,20,400,20,'En çok {T} ms sürer');
mix2('e422','🌐 Güvenli Tarayıcı Eklentisi','Kullanıcıların A oranı güncel tarayıcı kullanır; güncelde korunma P₁, eskide P₂; saldırı engellenir mi?','Güncel oran A',.75,'Güncelde korunma p₁',.95,'Eskide p₂',.6,'Saldırı engellenir');
bnAll('e423','💾 Çevrimdışı Yedek Doğrulaması','N yedek diskin her biri p olasılıkla salt-okunur kilitlidir; tüm diskler kilitli mi?','Disk N',6,2,14,'Kilitli p',.92,'Tüm diskler kilitli');
ser2('e424','🔐 VPN ve Sertifika Uyumu','VPN tüneli P₁ ve TLS sertifikası P₂ bağımsızdır; bağlantı her iki katmandan da güvenli geçer mi?','VPN p₁',.95,'TLS p₂',.97,'Tam güvenli bağlantı');
hyDist('e425','💻 Kurumsal Cihaz Envanteri','N dizüstü bilgisayarın K tanesi tam disk şifreli; M cihaz seçilince kaçı şifreli çıkar?','Cihaz N',28,8,50,'Şifreli K',22,'Seçilen M',6);
noAdj2('e426','🚨 Art Arda İhlal Önleme','N haftada her hafta siber uyarı olasılığı p; art arda iki hafta uyarı çıkmaz mı?','Hafta sayısı N',12,3,24,'Uyarı p',.15,'Art arda iki uyarı yok');

/* 21) Bulut Yedekleme ve Veri Bütünlüğü (e427-e436) */
bnTail('e427','☁️ Dağıtık Parça Kurtarma','N veri parçasının her biri p olasılıkla sağlamdır; dosyayı kurtarmak için en az K parça sağlam mı?','Parça N',10,3,20,'Sağlam p',.9,'Gerekli en az K',7,'En az {K} parça sağlam');
par2('e428','🗄️ Çift Bölge Veri Merkezi','İki coğrafi bölgenin çalışma olasılığı P₁ ve P₂; veri en az bir bölgeden erişilebilir mi?','Bölge 1 p₁',.96,'Bölge 2 p₂',.94,'Veri erişilebilir');
bnNone('e429','🧩 Sağlama Toplamı (Checksum) Hatası','N bloğun her birinde p olasılıkla bit kayması olur; dosya bloklarının tamamı hatasız mı?','Blok sayısı N',25,5,50,'Hata p',.02,'Tüm bloklar hatasız');
exLe('e430','⚡ Anlık Yedekten Geri Yükleme','Sunucu kurtarma süresi ortalama L dakikadır (üstel); en çok T dakikada geri döner mi?','Ortalama L (dk)',6,1,20,1,'Sınır T (dk)',10,2,30,1,'En çok {T} dk sürer');
hyDist('e431','💿 Arşiv Kartuşu Kontrolü','N yedek kartuşun K tanesi test edilmiş; M kartuş seçilince kaçı testli çıkar?','Kartuş N',24,8,45,'Testli K',14,'Seçilen M',6);
poEq('e432','🔄 Saatlik Senkronizasyon Çakışması','Saatte ortalama λ eşzamanlı düzenleme gelir (Poisson); bir saatte tam K çakışma yaşanır mı?','λ (olay/saat)',2,.5,6,'Tam K olay',2,'Tam {K} çakışma');
equalBin('e433','⚖️ İki Küme Eşit Yük Paylaşımı','İki bulut kümesinin her birinde N iş p olasılıkla tamamlanır; iki kümede eşit iş biter mi?','İş sayısı N',10,3,20,'Tamamlanma p',.8,'İki küme eşit iş bitirir');
nmLe('e434','⏱️ Yedekleme Tamamlanma Süresi','Gece yedeği süresi Normal(μ, σ) dakikadır; bakım penceresi H dk içinde biter mi?','Ortalama μ (dk)',42,15,90,5,'Sapma σ (dk)',8,2,20,2,'Sınır H (dk)',55,15,100,5,'Yedek ≤ {H} dk biter');
bnEq('e435','📦 Replikasyon Kopya Sayısı','N düğümün her biri p olasılıkla senkronize olur; tam K düğüm güncel kalır mı?','Düğüm N',8,2,16,'Güncel p',.85,'Tam K düğüm',7,'Tam {K} düğüm güncel');
kCheck3('e436','🔍 Üçlü Veri Bütünlüğü Taraması','Her tarama motoru bozuk bloğu p olasılıkla yakalar (3 motor); N bozuk bloğun tamamı yakalanır mı?','Motor p',.75,'Blok N',4,'Tüm bozuk bloklar yakalanır');

/* 22) Ağ İletişimi ve Hata Düzeltme (e437-e446) */
bnMax('e437','📡 Paket Kaybı Toleransı','N paketin her biri p olasılıkla kaybolur; en çok K paket kaybolup akış sürer mi?','Paket N',15,4,30,'Kayıp p',.08,'En çok kayıp K',2,'En çok {K} paket kaybolur');
bnTail('e438','🔗 Çoğunluk Oylamalı Bit Çözümü','Tek bit N kez gönderilir (her biri p olasılıkla doğru); çoğunlukla en az K doğru gelir mi?','Tekrar N',7,3,15,'Doğru p',.85,'En az K doğru',4,'En az {K} doğru gelir');
exLe('e439','⚡ Ağ Gecikmesi (Latency) Sınırı','Paket gidiş-dönüş süresi ortalama L ms’dir (üstel); en çok T ms içinde ulaşır mı?','Ortalama L (ms)',18,5,60,2,'Hedef T (ms)',25,5,80,5,'En çok {T} ms gecikme');
poTail('e440','📶 Baz İstasyonu Bağlantı İsteği','Saniyede ortalama λ bağlantı isteği gelir (Poisson); saniyede en az K istek gelir mi?','λ (istek/sn)',4,.5,10,'En az K istek',5,'En az {K} istek gelir');
emptyBox('e441','🔀 Yük Dengeleyici Kuyruk Boşluğu','M istek N sunucuya rastgele dağıtılır; 1. sunucu hiç istek almadan boş kalır mı?','Sunucu N',6,2,15,'İstek M',8,'1. sunucu boş kalır');
nmTol('e442','🧭 Saat Senkronizasyonu (NTP) Sapması','Ağ saati sapması Normal(0, σ) ms’dir; ±tol ms hassasiyet sınırında kalır mı?','Sapma σ (ms)',2,.5,8,.5,'Tolerans (ms)',3,.5,12,.5,'|Sapma| ≤ {T} ms');
hyAll('e443','🔌 Fiber Optik Patch Kablo','N kablonun K tanesi testten tam puan almış; M kablo bağlanınca hepsi tam puanlı mı?','Kablo N',25,6,45,'Tam puanlı K',19,'Bağlanan M',4,'Hepsi tam puanlı');
par2('e444','🌐 Çift İnternet Omurgası','Birincil ve yedek fiber hattın kesintisiz çalışma olasılığı P₁ ve P₂; bağlantı sürer mi?','Ana hat p₁',.96,'Yedek hat p₂',.92,'Bağlantı kesilmez');
geEq('e445','🔁 İlk Başarılı El Sıkışma (ACK)','Her denemede paket ulaşma olasılığı p; ilk onay tam K. denemede mi alınır?','Ulaşma p',.6,'Deneme K',2,10,'İlk onay {K}. denemede');
allSlots('e446','📡 Tüm Kanallara Trafik Dağılımı','N veri paketi K kanala rastgele yönlendirilir; her kanalda en az bir paket geçer mi?','Kanal K',4,2,5,'Paket N',9,'Tüm kanallar kullanılır');

/* 23) Dijital Gizlilik ve Erişim Kontrolü (e447-e456) */
hyDist('e447','📱 Uygulama İzin Denetimi','Mağazadaki N uygulamanın K tanesi yalnızca zorunlu izinleri ister; M uygulamada kaçı temiz çıkar?','Uygulama N',30,10,50,'Temiz izinli K',18,'Seçilen M',6);
bnTail('e448','🔒 Kişisel Veri Anonimleştirme','N veri sütununun her biri p olasılıkla maskelenir; en az K sütun maskeli mi?','Sütun N',12,3,25,'Maskeleme p',.9,'En az K sütun',11,'En az {K} sütun maskeli');
bnNone('e449','🕵️ Çerez Onayı İhlali Kontrolü','N sayfanın her birinde p olasılıkla izinsiz takipçi bulunur; sitede hiç takipçi çıkmaz mı?','Sayfa N',15,3,30,'Takipçi p',.04,'Hiç takipçi çıkmaz');
mix2('e450','🛡️ Gizlilik Ayarı Tercihi','Kullanıcıların A oranı varsayılanı düzenler; düzenleyende koruma P₁, diğerinde P₂; veri korunur mu?','Ayarlayan A',.45,'Düzenleyende p₁',.92,'Varsayılanda p₂',.55,'Veri korunur');
exGe('e451','⏳ Geçici Erişim Bağlantısı Ömrü','Paylaşım bağlantısı ortalama L saat açık kalır (üstel); en az T saat aktif kalır mı?','Ortalama L (saat)',6,1,24,1,'Süre T (saat)',5,1,24,1,'En az {T} saat aktif');
samePick('e452','🔢 Anonim Grup Kimliği Eşleşmesi','İki kullanıcı 1…N arasında rastgele anonim grup etiketi alır; aynı gruba düşerler mi?','Grup sayısı N',10,2,40,'Aynı gruba düşerler');
bnAll('e453','📜 KVKK / GDPR Açık Rıza Kaydı','N formun her biri p olasılıkla açık rıza kutucuğunu ayrı sunar; hepsi uyumlu mu?','Form N',8,2,18,'Uyum p',.92,'Tüm formlar uyumlu');
hyAny('e454','🔍 Erişim Günlüğü (Log) Denetimi','N oturum kaydından K tanesi yetkisiz deneme; M kayıt incelenince en az biri saptanır mı?','Kayıt N',40,10,80,'Yetkisiz K',4,'İncelenen M',8,'En az biri saptanır');
nmTol('e455','📊 Diferansiyel Gizlilik Gürültüsü','Eklenen Laplace/Normal gürültü sapması Normal(0, σ)’dır; analiz hatası ±tol içinde kalır mı?','Sapma σ',1.5,.2,5,.2,'Tolerans',2.5,.5,8,.5,'|Hata| ≤ {T}');
ser2('e456','🗝️ Rol ve Zaman Kısıtı Uyumu','Yetkili rol kontrolü P₁ ve çalışma saati kontrolü P₂ bağımsızdır; erişim her iki koşulu da sağlar mı?','Rol uyumu p₁',.9,'Saat uyumu p₂',.85,'İki koşul sağlanır');

/* 24) Yapay Zekâ Etiği ve Adil Veri Setleri (e457-e466) */
hyAny('e457','⚖️ Azınlık Grubu Temsili','Verideki N örneğin K tanesi yeterince temsil edilmeyen gruptan; M örnekte en az biri var mı?','Veri sayısı N',36,10,60,'Grup örneği K',6,'Seçilen M',6,'En az bir örnek temsil edilir');
hyDist('e458','🌍 Çok Dilli Eğitim Derlemi','N metnin K tanesi yerel lehçelerden derlenmiş; M metin seçilince kaçı yerel lehçe olur?','Metin N',30,10,50,'Yerel K',10,'Seçilen M',6);
agr2('e459','🏷️ Etik Kurul Çift Değerlendirmesi','İki bağımsız etik değerlendirici P₁ ve P₂ olasılıkla tutarlı karar verir; aynı kararda birleşir mi?','1. üye tutarlılığı',.9,'2. üye tutarlılığı',.87,'Kurul uzlaşır');
bnTail('e460','🔍 Önyargı (Bias) Testi Geçişi','N alt grubun her biri p olasılıkla adalet eşiğini geçer; en az K alt grup geçer mi?','Alt grup N',10,3,20,'Geçme p',.85,'En az K grup geçer',9,'En az {K} alt grup geçer');
pollErr('e461','📊 Grup Oranı Sapma Sınırı','Gerçek temsiliyet p olan kümede n örnek seçilir; örneklem oranı p’den en çok d sapar mı?','Örneklem n',40,10,100,'Gerçek oran p',.5,'Hata payı d',.1,'Sapma ≤ {d}');
bnNone('e462','🛡️ Kişisel Veri Sızıntı Taraması','N sentetik kaydın her birinde p olasılıkla gerçek kişi izi kalır; tüm kayıtlar temiz mi?','Kayıt N',20,5,40,'İz kalma p',.02,'Tüm kayıtlar temiz');
par2('e463','🚨 Çift Halüsinasyon Filtresi','İki bağımsız doğrulama filtresi hatalı çıktıyı P₁ ve P₂ olasılıkla yakalar; en az biri yakalar mı?','Filtre 1 p₁',.85,'Filtre 2 p₂',.8,'Hatalı çıktı yakalanır');
unifRatio('e464','📝 İnsan Denetimi Örneklemi','Günlük A karar insan denetimine, B karar doğrudan arşive gider; rastgele karar denetlenir mi?','Denetlenen A',3,1,15,1,'Doğrudan B',7,1,20,1,'Karar insan denetiminde');
kCheck3('e465','🔬 Üç Aşamalı Etik Uyum Kontrolü','Her etik kontrol adımı sorunlu kuralı p olasılıkla bulur (3 adım); N sorunun tamamı bulunur mu?','Adım başarısı p',.7,'Sorun sayısı N',4,'Tüm sorunlar bulunur');
nmGe('e466','📈 Açıklanabilirlik Skoru (SHAP)','Model açıklama tutarlılığı Normal(μ, σ) puandır; kabul eşiği H puanı aşar mı?','Ortalama μ',82,50,98,2,'Sapma σ',6,2,15,1,'Eşik H',80,50,98,2,'Skor ≥ {H}');

/* 25) Makine Öğrenmesi Doğrulama ve Güven (e467-e476) */
bnTail('e467','🎯 Test Kümesi Doğruluk Hedefi','N test örneğinin her birini model p olasılıkla doğru tahmin eder; en az K doğru olur mu?','Örnek N',16,4,30,'Doğruluk p',.85,'En az K doğru',13,'En az {K} doğru tahmin');
nmMean('e468','📉 Çapraz Doğrulama Ortalaması','M katmanlı test hatası Normal(0, σ) sapmalıdır; ortalama sapma ±tol içinde mi?','Katman M',5,2,15,'Sapma σ',.06,.01,.2,.01,'Tolerans',.05,.01,.2,.01,'|Ortalama hata| ≤ {T}');
bnAll('e469','🔁 Tekrarlanabilirlik Tohumu','N eğitim koşusunun her biri p olasılıkla hedef yakınsamaya ulaşır; hepsi yakınsar mı?','Koşu N',6,2,12,'Yakınsama p',.9,'Tüm koşular yakınsar');
hyDist('e470','🏷️ Etiket Kalitesi Örneklemesi','N etiketin K tanesi uzman onaylı; M etiket incelenince kaçı uzman onaylı çıkar?','Etiket N',30,10,50,'Onaylı K',21,'İncelenen M',6);
exLe('e471','⚡ Model Çıkarım (Inference) Süresi','Bir sorgunun yanıt süresi ortalama L ms’dir (üstel); en çok T ms’de yanıt üretilir mi?','Ortalama L (ms)',40,10,120,5,'Sınır T (ms)',60,10,200,10,'En çok {T} ms sürer');
mix2('e472','🌦️ Dağılım Kayması Dayanıklılığı','Verinin A oranı yeni dönemden gelir; bilindikte doğruluk P₁, yenide P₂; tahmin doğru mu?','Yeni veri A',.3,'Bilindik p₁',.92,'Yeni veri p₂',.75,'Tahmin doğru çıkar');
par2('e473','🧪 Çift Model (Ensemble) Yakalaması','İki farklı model anomalileri P₁ ve P₂ olasılıkla saptar; en az biri anomaliyi yakalar mı?','Model 1 p₁',.84,'Model 2 p₂',.79,'En az bir model yakalar');
bnMax('e474','⚠️ Yanlış Alarm Sınırı','N tahminde her biri p olasılıkla yanlış uyarı verir; en çok K yanlış uyarı çıkar mı?','Tahmin N',20,5,40,'Yanlış uyarı p',.08,'En çok K uyarı',2,'En çok {K} yanlış uyarı');
poTail('e475','📡 Canlı Veri Akışı Hızı','Saniyede ortalama λ çıkarım isteği gelir (Poisson); saniyede en az K istek gelir mi?','λ (istek/sn)',5,1,10,'En az K istek',6,'En az {K} istek gelir');
bnEq('e476','🔀 Hiperparametre Denemesi','N rastgele yapılandırmanın her biri p olasılıkla iyi sonuç verir; tam K yapılandırma başarılı mı?','Deneme N',8,2,16,'Başarı p',.4,'Tam K başarılı',3,'Tam {K} yapılandırma iyi');

/* 26) Robotik ve Otonom Sensör Güvenliği (e477-e486) */
par2('e477','🦾 LiDAR ve Kamera Sensör Füzyonu','LiDAR P₁ ve stereo kamera P₂ olasılıkla engeli algılar; en az biri engeli görür mü?','LiDAR p₁',.95,'Kamera p₂',.9,'En az biri algılar');
nmTol('e478','📐 Robotik Kol Konumlama Hatası','Hassas kol konum sapması Normal(0, σ) mm’dir; ±tol mm içinde durur mu?','Sapma σ (mm)',.2,.05,1,.05,'Tolerans (mm)',.4,.1,1.5,.1,'|Sapma| ≤ {T} mm');
exLe('e479','🛑 Acil Frenleme Tepki Süresi','Sensörün fren komut süresi ortalama L ms’dir (üstel); en çok T ms’de tepki verir mi?','Ortalama L (ms)',15,5,50,5,'Sınır T (ms)',25,5,80,5,'En çok {T} ms tepki');
bnTail('e480','🔋 Depo Robotu Şarj Döngüsü','N robotun her biri p olasılıkla vardiyayı tek şarjla tamamlar; en az K robot tamamlar mı?','Robot N',12,3,25,'Tamamlama p',.88,'En az K robot',10,'En az {K} robot tamamlar');
hyDist('e481','⚙️ Aktüatör Kalite Kontrolü','N motorun K tanesi yüksek tork testinden geçmiş; M motor seçilince kaçı testli çıkar?','Motor N',24,8,45,'Testli K',18,'Seçilen M',6);
bnNone('e482','🧭 Çarpışma Önleme Güvencesi','N manevrada her birinde p olasılıkla yakın geçiş uyarısı olur; hiç uyarı olmadan geçilir mi?','Manevra N',15,3,30,'Uyarı p',.03,'Tüm manevralar temiz');
noOverlap('e483','📦 Koridor Robotu Geçiş Planı','İki otonom taşıyıcı 1 dakikalık dar koridoru bağımsız seçer, her biri d dk geçer; çakışmazlar mı?','Geçiş süresi d',.2,'Koridorda çakışmazlar');
ser2('e484','🤖 Kavrama ve Denge Uyumu','Sensör tutuşu P₁ ve denge kontrolü P₂ bağımsızdır; robot nesneyi güvenle taşır mı?','Tutuş p₁',.94,'Denge p₂',.95,'Güvenle taşınır');
poMax('e485','📡 Otonom Filo Rota Güncellemesi','Dakikada ortalama λ rota çakışması bildirilir (Poisson); en çok K yeniden planlama olur mu?','λ (çakışma/dk)',2,.5,7,'En çok K plan',3,'En çok {K} yeniden plan');
bnAll('e486','🔌 Otonom Şarj İstasyonu Kenetlenmesi','N robotun her biri p olasılıkla ilk seferde yuvaya oturur; tüm robotlar ilk denemede oturur mu?','Robot N',7,2,15,'Kenetlenme p',.92,'Tamamı ilk seferde oturur');

/* 27) Sivil Katılım ve Adil Temsil (e487-e496) */
hyDist('e487','🏛️ Mahalle Meclisi Temsili','N gönüllünün K tanesi genç katılımcı; M kişilik mecliste kaç genç temsilci olur?','Gönüllü N',30,10,50,'Genç K',10,'Meclis M',6);
unifPick('e488','🎙️ Kura ile Söz Sırası Adaleti','N katılımcıdan K tanesi ilk kez katılıyor; rastgele kurada ilk sözü yenilerden biri alır mı?','Katılımcı N',25,5,50,'Yeni katılımcı K',8,'Yeni katılımcı seçilir');
orderAdj('e489','🤝 Komşu Çalışma Grubu Sırası','N temsilci masalara rastgele oturur; iki ortak projeli temsilci yan yana gelir mi?','Temsilci N',10,3,25,'İki temsilci yan yana');
roundAdj('e490','⭕ Yuvarlak Masada Eşit Diyalog','N kişi yuvarlak masada rastgele yer alır; iki moderatör yan yana oturur mu?','Kişi N',8,3,20,'Moderatörler yan yana');
bnTail('e491','🗳️ Katılımcı Bütçe Oylaması','N mahalle sakininin her biri p olasılıkla projeye oy verir; en az K oy çıkar mı?','Katılımcı N',20,5,40,'Oy verme p',.65,'En az K oy',13,'En az {K} oy çıkar');
pair2('e492','👥 İkili Ortak Proje Eşleşmesi','2N katılımcı rastgele ikişerli eşlenir; iki gönüllü arkadaş aynı çifte düşer mi?','Çift sayısı N',7,2,16,'Arkadaşlar eşleşir');
pollErr('e493','📋 Mahalle İhtiyaç Anketi','Gerçek destek oranı p olan mahallede n kişiyle görüşülür; sonuç p’den en çok d sapar mı?','Örneklem n',50,10,100,'Gerçek oran p',.6,'Hata payı d',.1,'Sapma ≤ {d}');
hyAny('e494','🌿 Kent Konseyi Danışma Kurulu','N uzmandan K tanesi çevre mühendisi; M uzman davet edilince en az bir çevre mühendisi var mı?','Uzman N',28,8,50,'Çevre müh. K',6,'Davet edilen M',5,'En az bir çevre müh.');
allSlots('e495','🏘️ Tüm Semtlere Temsilci Dağılımı','N gönüllü K semt komitesine rastgele atanır; her komitede en az bir gönüllü olur mu?','Komite K',4,2,5,'Gönüllü N',10,'Tüm komitelerde üye var');
bnAll('e496','📢 Açık Oturum Katılım Sözü','N konuşmacının her biri p olasılıkla süre sınırına uyar; tüm konuşmacılar süreye uyar mı?','Konuşmacı N',8,2,16,'Süreye uyma p',.9,'Tüm konuşmacılar uyar');

/* 28) Erişilebilirlik ve Kapsayıcı Tasarım (e497-e506) */
bnTail('e497','♿ Rampa ve Asansör Uygunluğu','N kamu binasının her biri p olasılıkla tam erişilebilir rampalıdır; en az K bina uygun mu?','Bina N',16,4,30,'Uygunluk p',.8,'En az K bina',12,'En az {K} bina uygun');
hyAll('e498','📖 Sesli ve Braille Kitap Rafı','N yeni yayının K tanesi erişilebilir formatta; M kitap seçilince hepsi erişilebilir çıkar mı?','Yayın N',25,8,45,'Erişilebilir K',18,'Seçilen M',4,'Hepsi erişilebilir çıkar');
bnAll('e499','🎬 Altyazı ve İşaret Dili Uyumu','N eğitim videosunun her biri p olasılıkla tam senkron altyazılıdır; tüm videolar tam uyumlu mu?','Video N',10,2,20,'Altyazı p',.94,'Tüm videolar uyumlu');
par2('e500','🚇 İstasyon Asansör Yedekliliği','İki metro giriş asansörünün çalışma olasılıkları P₁ ve P₂; en az biri aktif çalışır mı?','Asansör 1 p₁',.95,'Asansör 2 p₂',.92,'En az bir asansör aktif');
nmGe('e501','🎨 Renk Kontrast Oranı Denetimi','Arayüz kontrast oranı Normal(μ, σ) birimdir; WCAG eşiği H’nin üzerinde kalır mı?','Ortalama μ',5.8,3,12,.2,'Sapma σ',.8,.2,2.5,.1,'WCAG eşiği H',4.5,3,12,.2,'Kontrast ≥ {H}');
hyDist('e502','🚦 Sesli Yaya Sinyali Kontrolü','N kavşağın K tanesinde sesli yönlendirme aktif; M kavşak incelenince kaçında aktif çıkar?','Kavşak N',30,10,50,'Sesli aktif K',21,'İncelenen M',6);
exLe('e503','🖥️ Ekran Okuyucu Odak Tepkisi','Menü geçiş odaklama süresi ortalama L ms’dir (üstel); en çok T ms’de sesli okunur mu?','Ortalama L (ms)',35,10,100,5,'Sınır T (ms)',50,10,150,5,'En çok {T} ms tepki');
bnNone('e504','⌨️ Klavye Erişimi Engel Testi','N sayfa bileşeninin her birinde p olasılıkla klavye tuzağı bulunur; hiç tuzak bulunmaz mı?','Bileşen N',20,5,40,'Tuzak p',.02,'Hiç klavye tuzağı yok');
unifPick('e505','🚌 Alçak Tabanlı Otobüs Gelişi','Filodaki N otobüsün K tanesi tekerlekli sandalye rampalı; ilk gelen otobüs rampalı mı?','Otobüs N',24,6,50,'Rampalı K',18,'Gelen otobüs rampalı');
kCheck3('e506','🔍 Üçlü Erişilebilirlik Denetimi','Her denetim aracı kontrast hatasını p olasılıkla yakalar (3 araç); N hatanın hepsi yakalanır mı?','Araç başarısı p',.75,'Hata sayısı N',4,'Tüm hatalar yakalanır');

/* 29) Mahalle Dayanışması ve Gönüllülük (e507-e516) */
bnTail('e507','🍲 Topluluk Mutfağı Gönüllüleri','N gönüllünün her biri p olasılıkla vardiyaya zamanında gelir; en az K gönüllü gelir mi?','Gönüllü N',14,4,30,'Gelme p',.85,'En az K gönüllü',11,'En az {K} gönüllü gelir');
hyDist('e508','📚 Mahalle Kitap Takas Kutusu','Kutudaki N kitabın K tanesi bilim-kurgu/popüler bilim; M kitap alınınca kaçı bilim kitabı olur?','Kitap N',28,8,50,'Bilim K',11,'Alınan M',6);
poTail('e509','🛠️ Alet Kütüphanesi Ödünç Talebi','Günde ortalama λ ödünç alet talebi gelir (Poisson); bir günde en az K talep olur mu?','λ (talep/gün)',4,.5,10,'En az K talep',5,'En az {K} talep gelir');
bnAll('e510','🛒 İhtiyaç Paketi Dağıtımı','N gönüllü sürücünün her biri p olasılıkla teslimatı tamamlar; tüm paketler ulaşır mı?','Sürücü N',8,2,16,'Tamamlama p',.94,'Tüm paketler ulaşır');
meetWin('e511','🤝 Anahtar Teslim Buluşması','İki komşu T dakikalık aralıkta gelir; geliş farkları en çok W dk olursa buluşurlar mı?','Aralık T (dk)',40,10,90,'Bekleme W (dk)',10,'Fark ≤ {W} dk buluşurlar');
unifPick('e512','🌳 Kent Bahçesi Sulama Sırası','N gönüllünün K tanesi sabah grubundadır; kurada ilk gün sabah grubundan biri çıkar mı?','Gönüllü N',20,5,40,'Sabah grubu K',9,'Sabah grubu seçilir');
hyAny('e513','🧥 Kışlık Paylaşım Askısı','N montun K tanesi çocuk bedeni; M mont seçilince en az bir çocuk montu bulunur mu?','Mont N',24,8,45,'Çocuk montu K',6,'Seçilen M',5,'En az bir çocuk montu');
bnMax('e514','📦 Gıda Kolisi Eksik Kontrolü','N kolinin her birinde p olasılıkla bir ürün unutulur; en çok K kolide eksik olur mu?','Koli N',15,4,30,'Unutma p',.06,'En çok K eksik',1,'En çok {K} kolide eksik');
nmGe('e515','🥕 Topluluk Hasadı Miktarı','Haftalık sebze hasadı Normal(μ, σ) kg’dır; mahalle hedefi H kg aşılır mı?','Ortalama μ (kg)',45,15,90,5,'Sapma σ (kg)',8,2,20,2,'Hedef H (kg)',40,15,90,5,'Hasat ≥ {H} kg');
derange('e516','🎁 Yıl Sonu Kitap Değişimi','N komşu birer kitap getirip rastgele çeker; hiç kimse kendi getirdiği kitabı geri çekmez mi?','Komşu N',7,2,10,'Hiçbiri kendi kitabını çekmez');

/* 30) Medya Okuryazarlığı ve Bilgi Doğrulama (e517-e526) */
mix2('e517','📰 Kaynak Doğrulama Oranı','Paylaşımların A oranı birincil bilimsel kaynaktır; birincilde doğruluk P₁, ikincilde P₂; bilgi doğru mu?','Birincil kaynak A',.6,'Birincilde p₁',.95,'İkincilde p₂',.45,'Bilgi doğru çıkar');
agr2('e518','🔎 İki Doğrulama Editörü Uyumu','İki bağımsız editör iddiayı P₁ ve P₂ olasılıkla doğru inceler; aynı kararda uzlaşırlar mı?','1. editör p₁',.9,'2. editör p₂',.86,'Editörler uzlaşır');
bnTail('e519','🎓 Doğru Kaynak Ayırt Etme','N öğrencinin her biri p olasılıkla manipülatif başlığı fark eder; en az K öğrenci fark eder mi?','Öğrenci N',20,5,35,'Fark etme p',.75,'En az K öğrenci',15,'En az {K} öğrenci fark eder');
hyDist('e520','📚 Hakemli Makale Havuzu','N gönderinin K tanesi istatistiksel veri içeriyor; M gönderide kaçında veri yer alır?','Gönderi N',30,10,50,'Veri içeren K',12,'Seçilen M',6);
exLe('e521','⏱️ Yanlış Bilgi Düzeltme Süresi','Editör ekibinin doğrulama süresi ortalama L saattir (üstel); en çok T saatte düzeltilir mi?','Ortalama L (saat)',3,.5,12,.5,'Hedef T (saat)',4,1,16,1,'En çok {T} saatte düzeltilir');
bnNone('e522','🔗 Kırık Kaynak Bağlantısı','N referans linkinin her biri p olasılıkla erişilemez olur; tüm referanslar çalışır mı?','Link N',12,3,25,'Kırılma p',.03,'Tüm linkler çalışır');
kCheck3('e523','🛡️ Üçlü Teyit Protokolü','Her teyit adımı hatalı alıntıyı p olasılıkla yakalar (3 adım); N alıntının hepsi kontrol edilir mi?','Teyit gücü p',.8,'Alıntı N',4,'Tüm hatalı alıntılar yakalanır');
poMax('e524','📢 Günlük Düzeltme Bülteni','Haftada ortalama λ düzeltme talebi gelir (Poisson); haftada en çok K talep olur mu?','λ (talep/hafta)',2.5,.5,7,'En çok K talep',4,'En çok {K} talep');
hyAny('e525','🖼️ Görsel Ters Arama Denetimi','N görselin K tanesi bağlam dışı kullanılmış; M görsel incelenince en az biri yakalanır mı?','Görsel N',28,8,50,'Bağlam dışı K',5,'İncelenen M',6,'En az biri yakalanır');
bnEq('e526','📊 Grafik Eksen Kontrolü','N haber grafiğinin her biri p olasılıkla ölçek hatasızdır; tam K grafik hatasız çizilmiş mi?','Grafik N',10,2,20,'Hatasız p',.8,'Tam K grafik',8,'Tam {K} grafik hatasız');

/* 31) Açık Veri, Şeffaflık ve Etik Denetim (e527-e536) */
bnTail('e527','📂 Açık Veri Portalı Güncelliği','N belediye veri setinin her biri p olasılıkla günceldir; en az K veri seti güncel mi?','Veri seti N',16,4,30,'Güncel p',.82,'En az K set',13,'En az {K} set güncel');
hyDist('e528','🧾 Kamu İhale Şeffaflık Örneklemi','N dosyanın K tanesi açık ihale belgeli; M dosya incelenince kaçında tam belge var?','Dosya N',30,10,50,'Tam belgeli K',21,'İncelenen M',6);
bnAll('e529','📋 Çıkar Çatışması Beyanı','N kurul üyesinin her biri p olasılıkla eksiksiz beyan sunar; tamamı eksiksiz mi?','Üye N',8,2,16,'Tam beyan p',.95,'Tüm beyanlar tam');
hyAny('e530','🔍 Bağımsız Mali Denetim','N harcama kaleminden K tanesinde belge eksiği var; M kalem seçilince en az bir eksik bulunur mu?','Kalem N',40,10,70,'Eksikli K',4,'Seçilen M',7,'En az bir eksik bulunur');
poEq('e531','📨 Bilgi Edinme Başvurusu','Günde ortalama λ açık veri talebi gelir (Poisson); bir günde tam K talep gelir mi?','λ (talep/gün)',3,.5,8,'Tam K talep',3,'Tam {K} talep gelir');
exLe('e532','⏱️ Veri Talebi Yanıt Süresi','Başvuruya yanıt süresi ortalama L iş günüdür (üstel); en çok T iş gününde yanıtlanır mı?','Ortalama L (gün)',4,1,12,1,'Hedef T (gün)',6,1,15,1,'En çok {T} günde yanıt');
nmGe('e533','📊 Bütçe Gerçekleşme Tutarlılığı','Planlanan ile gerçekleşen oran Normal(μ, σ) %’dir; minimum H % uyum sağlanır mı?','Ortalama μ (%)',93,75,100,1,'Sapma σ (%)',3,1,10,.5,'Hedef H (%)',90,70,100,1,'Uyum ≥ %{H}');
bnNone('e534','🔐 Anonim İhbar Kutusu Gizliliği','N bildirimin her birinde p olasılıkla üstveri sızıntısı riski var; hiç sızıntı olmaz mı?','Bildirim N',20,5,40,'Risk p',.01,'Sıfır üstveri sızıntısı');
agr2('e535','⚖️ Çift Denetçi Rapor Uyumu','İki bağımsız denetçi P₁ ve P₂ olasılıkla doğru tespit yapar; aynı sonuca ulaşırlar mı?','1. denetçi p₁',.92,'2. denetçi p₂',.89,'Denetçiler aynı sonuçta');
unifPick('e536','🏛️ Kura ile Rastgele Denetim','N departmandan K tanesi mali yoğunluklu; adil kurada ilk denetim bu gruptan birine çıkar mı?','Departman N',24,6,50,'Yoğun K',8,'Yoğun departman seçilir');

/* 32) Toplu Taşıma ve Yeşil Şehir Hareketliliği (e537-e546) */
bnTail('e537','🚌 Elektrikli Otobüs Filosu Dakikliği','N hattın her biri p olasılıkla zamanında kalkar; en az K hat dakik mi?','Hat sayısı N',15,4,30,'Dakiklik p',.88,'En az K hat',13,'En az {K} hat dakik');
unifRatio('e538','🚋 Tramvay Durağı Bekleme Şansı','Tramvay her A+B dakikada gelir, ilk A dakikada binmek hedeftir; bekleme A dakikanın altında mı?','Hedef pencere A',4,1,12,1,'Kalan süre B',6,1,15,1,'Bekleme ≤ hedef');
exLe('e539','🔌 Hızlı Şarj Kuyruğu Boşalması','Otobüs şarj noktası boşalma süresi ortalama L dk’dır (üstel); en çok T dk’da boşalır mı?','Ortalama L (dk)',10,2,30,2,'Sınır T (dk)',12,2,35,2,'En çok {T} dk sürer');
hyDist('e540','♿ Toplu Taşıma Sesli Anons','N otobüsün K tanesinde sesli durak anonsu aktif; M otobüs kontrol edilince kaçında aktif çıkar?','Otobüs N',30,10,50,'Aktif K',22,'Kontrol M',6);
nmLe('e541','⏱️ Metro Ring Sefer Süresi','Ring sefer süresi Normal(μ, σ) dakikadır; hedef H dakikanın altında tamamlanır mı?','Ortalama μ (dk)',24,10,45,1,'Sapma σ (dk)',3,.5,8,.5,'Hedef H (dk)',28,10,50,1,'Sefer ≤ {H} dk');
bnMax('e542','🔋 Batarya Menzil Uyarısı','N elektrikli minibüsün her birinde p olasılıkla ara şarj gerekir; en çok K araçta gerekir mi?','Araç N',12,3,25,'Ara şarj p',.12,'En çok K araç',2,'En çok {K} araçta gerekir');
poTail('e543','🚲 Park-Et-Devam-Et İstasyonu','Saatte ortalama λ sürücü bisiklete geçer (Poisson); saatte en az K geçiş olur mu?','λ (kişi/saat)',5,1,12,'En az K geçiş',6,'En az {K} kişi geçer');
par2('e544','🚆 Çift Hatlı Metro Yedekliliği','Ana ve alternatif metro aktarma hatlarının çalışma olasılığı P₁ ve P₂; ulaşım sürer mi?','Hat 1 p₁',.96,'Hat 2 p₂',.93,'Ulaşım kesilmez');
emptyBox('e545','🚌 Durakta Boş Kalan Vagon/Otobüs','M yolcu N araca eşit olasılıkla biner; 1. araç tamamen boş kalır mı?','Araç N',5,2,12,'Yolcu M',7,'1. araç boş kalır');
bnAll('e546','🌿 Emisyonsuz Bölge Uyumu','N teslimat aracının her biri p olasılıkla elektrikli araçtır; tüm araçlar sıfır emisyonlu mu?','Araç N',7,2,15,'Elektrikli p',.88,'Tamamı sıfır emisyonlu');

/* 33) Bisiklet, Yaya Güvenliği ve Akıllı Kavşak (e547-e556) */
bnTail('e547','🚦 Akıllı Yeşil Dalga Koridoru','N kavşağın her birinde p olasılıkla yeşil dalga yakalanır; en az K kavşakta durmadan geçilir mi?','Kavşak N',8,3,16,'Yeşil p',.75,'En az K kavşak',6,'En az {K} kavşak yeşil');
unifRatio('e548','🚸 Yaya Geçidi Bekleme Süresi','Işık G sn yaya yeşili, R sn kırmızı yanar; rastgele varan yaya beklemeden geçer mi?','Yeşil G (sn)',25,5,60,5,'Kırmızı R (sn)',45,10,90,5,'Beklemeden geçer');
bnAny('e549','🦺 Yaya Reflektör Görünürlüğü','Akşam yürüyen N yayanın her biri p olasılıkla reflektörlüdür; en az biri reflektörlü mü?','Yaya N',5,1,15,'Reflektörlü p',.6,'En az bir reflektörlü');
hyDist('e550','🚲 Paylaşımlı Bisiklet Bakımı','İstasyondaki N bisikletin K tanesi tam şarjlı; M bisiklet incelenince kaçı tam şarjlı çıkar?','Bisiklet N',24,8,45,'Şarjlı K',16,'İncelenen M',5);
poEq('e551','🚴 Bisiklet Yolu Akışı','Dakikada ortalama λ bisikletli geçer (Poisson); bir dakikada tam K bisikletli geçer mi?','λ (bisiklet/dk)',3,.5,8,'Tam K bisiklet',3,'Tam {K} bisikletli');
exLe('e552','🛠️ Bisiklet Lastik Tamir İstasyonu','Tamir pompası bekleme süresi ortalama L dakikadır (üstel); en çok T dakikada boşalır mı?','Ortalama L (dk)',3,.5,10,.5,'Sınır T (dk)',4,1,12,1,'En çok {T} dk bekleme');
nmTol('e553','📏 Bisiklet Şeridi Genişlik Uyumu','Şerit genişlik sapması Normal(0, σ) cm’dir; güvenlik toleransı ±tol cm içinde mi?','Sapma σ (cm)',3,1,10,1,'Tolerans (cm)',5,1,15,1,'|Sapma| ≤ {T} cm');
bnAll('e554','💡 Kavşak LED Aydınlatması','N yaya geçidi lambasının her biri p olasılıkla tam güçte yanar; tüm lambalar yanar mı?','Lamba N',10,2,20,'Yanma p',.95,'Tüm lambalar yanar');
par2('e555','🚨 Çift Yaya Sensörü Güvenliği','Kızılötesi P₁ ve basınç P₂ sensörlerinden en az biri yaklaşan yayayı algılar mı?','Kızılötesi p₁',.93,'Basınç p₂',.91,'Yaya algılanır');
geEq('e556','🚲 İlk Kasklı Sürücü Gözlemi','Her bisikletlinin kask takma olasılığı p; gözlenen ilk kasklı tam K. sürücü mü olur?','Kask oranı p',.45,'Sıra K',2,10,'İlk kasklı {K}. sürücüde');

/* 34) Demiryolu ve Temiz Lojistik (e557-e566) */
bnTail('e557','🚆 Yüksek Hızlı Tren Dakikliği','N seferin her biri p olasılıkla vaktinde varır; en az K sefer dakik mi?','Sefer N',16,4,30,'Dakiklik p',.92,'En az K sefer',14,'En az {K} sefer dakik');
ser2('e558','🛤️ Sinyalizasyon ve Makas Uyumu','Hat sinyali P₁ ve makas kilidi P₂ bağımsızdır; tren iki güvenlik onayını da alır mı?','Sinyal p₁',.97,'Makas p₂',.96,'İki onay da alınır');
hyDist('e559','📦 Demiryolu Yük Vagonu Kontrolü','N vagonun K tanesi soğutmalı konteyner; M vagon seçilince kaçı soğutmalı olur?','Vagon N',28,8,50,'Soğutmalı K',10,'Seçilen M',6);
exGe('e560','🔋 Rejeneratif Fren Enerji Tutuşu','Frenleme enerjisi depolama süresi ortalama L dakikadır (üstel); en az T dakika şebekeye destek verir mi?','Ortalama L (dk)',5,1,15,1,'Hedef T (dk)',4,1,15,1,'En az {T} dk destek');
nmLe('e561','⏱️ Yük Aktarma Süresi Hedefi','İstasyon vinç aktarma süresi Normal(μ, σ) dakikadır; hedef H dk altında biter mi?','Ortalama μ (dk)',35,15,70,5,'Sapma σ (dk)',6,2,15,1,'Hedef H (dk)',42,15,80,5,'Aktarma ≤ {H} dk');
bnNone('e562','⚠️ Hemzemin Geçit Sensör Hatası','N geçit bariyerinin her birinde p olasılıkla gecikme yaşanır; tüm geçitler sorunsuz mu?','Geçit N',12,2,25,'Gecikme p',.02,'Tüm geçitler sorunsuz');
poTail('e563','🚆 İstasyon Biniş Yoğunluğu','Dakikada ortalama λ yolcu turnikeden geçer (Poisson); dakikada en az K yolcu geçer mi?','λ (kişi/dk)',6,1,12,'En az K yolcu',7,'En az {K} yolcu geçer');
emptyBox('e564','🚃 Sessiz Vagon Dağılımı','M yolcu N vagondan birini rastgele seçer; 1. vagon tamamen boş kalır mı?','Vagon N',6,2,12,'Yolcu M',8,'1. vagon boş kalır');
bnEq('e565','🔋 Hibrit Lokomotif Testi','N çekiş ünitesinin her biri p olasılıkla enerji geri kazanımını açar; tam K ünite açar mı?','Ünite N',8,2,16,'Açılma p',.8,'Tam K ünite',6,'Tam {K} ünite açar');
nmTol('e566','📏 Ray Genişlik Toleransı','Ray açıklık sapması Normal(0, σ) mm’dir; yüksek hız güvenliği ±tol mm içinde mi?','Sapma σ (mm)',1,.2,3,.2,'Tolerans (mm)',2,.5,5,.5,'|Sapma| ≤ {T} mm');

/* 35) Havacılık Emniyeti ve Hava Trafiği (e567-e576) */
kCheck3('e567','✈️ Üçlü Uçuş Kontrol Bilgisayarı','Her bağımsız bilgisayar hatayı p olasılıkla yakalar (3 bilgisayar); N kontrolün hepsi doğru mu?','Bilgisayar p',.9,'Kontrol N',5,'Tüm kontroller doğru');
par2('e568','📡 Çift İniş Radarı (ILS) Koruması','Ana ve yedek iniş yönlendirme vericisinin çalışma olasılığı P₁ ve P₂; en az biri aktif mi?','Ana ILS p₁',.96,'Yedek ILS p₂',.94,'En az biri aktif');
bnTail('e569','🧰 Uçuş Öncesi Kontrol Listesi','N teknik maddenin her biri p olasılıkla ilk turda onaylanır; en az K madde ilk turda onaylı mı?','Madde N',20,5,35,'Onay p',.92,'En az K madde',18,'En az {K} madde onaylı');
exLe('e570','🛫 Pist Boşaltma Süresi','Uçağın iniş sonrası pisti terk etme süresi ortalama L sn’dir (üstel); en çok T sn’de terk eder mi?','Ortalama L (sn)',35,10,90,5,'Sınır T (sn)',50,10,120,5,'En çok {T} sn sürer');
noOverlap('e571','🛬 Pist Kullanım Çakışmazlığı','İki eğitim uçağı 1 saatte rastgele slot seçer, her biri d saat pisti kullanır; slotlar çakışmaz mı?','Slot süresi d',.15,'Slotlar çakışmaz');
hyDist('e572','🦺 Can Yeleği ve Emniyet Denetimi','N koltuk altı kitin K tanesi yeni tarihli; M koltuk seçilince kaçı yeni tarihli çıkar?','Koltuk N',30,10,50,'Yeni kit K',24,'Kontrol M',6);
nmTol('e573','🧭 İrtifa Ölçer (Altimetre) Hassasiyeti','Basınç altimetresi sapması Normal(0, σ) feet’tir; güvenli aralık ±tol feet içinde mi?','Sapma σ (ft)',15,5,50,5,'Tolerans (ft)',25,5,80,5,'|Sapma| ≤ {T} ft');
bnNone('e574','🦅 Kuş Sürüsü Radar Uyarısı','N kalkış penceresinin her birinde p olasılıkla kuş uyarısı verilir; tüm kalkışlar temiz mi?','Pencere N',12,3,25,'Uyarı p',.04,'Tüm kalkışlar temiz');
poMax('e575','🗼 Hava Trafik Kulesi İletişim Yükü','Dakikada ortalama λ pilot çağrısı gelir (Poisson); dakikada en çok K çağrı gelir mi?','λ (çağrı/dk)',4,1,10,'Kapasite K',6,'En çok {K} çağrı');
bnAll('e576','🔋 Kara Kutu (FDR) Sinyal Pili','N acil konum vericisinin her biri p olasılıkla tam testten geçer; tümü testten geçer mi?','Verici N',6,2,14,'Geçme p',.95,'Tümü testten geçer');

/* 36) Uzay Görevleri ve Uydu Telemetrisi (e577-e586) */
bnTail('e577','🛰️ Küp Uydu Telemetri Paketleri','N telemetri paketinin her biri p olasılıkla yer istasyonuna eksiksiz ulaşır; en az K paket ulaşır mı?','Paket N',16,4,30,'Ulaşım p',.9,'En az K paket',14,'En az {K} paket ulaşır');
par2('e578','📡 Çift Yer İstasyonu Teması','Birincil ve yedek yer istasyonlarının uyduyu izleme olasılığı P₁ ve P₂; veri iner mi?','Ana istasyon p₁',.94,'Yedek istasyon p₂',.88,'En az bir istasyon alır');
hyDist('e579','🛸 Güneş Paneli Yedek Hücresi','Kutudaki N uzay hücresinin K tanesi radyasyona zırhlı; M hücre seçilince kaçı zırhlı çıkar?','Hücre N',24,8,45,'Zırhlı K',16,'Seçilen M',5);
exLe('e580','⏱️ Yıldız İzleyici Kilitlenme Süresi','Yön bulma sensörünün referans yıldıza kilitlenme süresi ortalama L sn’dir (üstel); en çok T sn sürer mi?','Ortalama L (sn)',8,2,25,1,'Sınır T (sn)',12,2,35,2,'En çok {T} sn sürer');
nmTol('e581','🧭 Yörünge İtki Düzeltmesi','İtki vektörü sapması Normal(0, σ) mrad’dır; güvenli yörünge koridoru ±tol mrad içinde mi?','Sapma σ (mrad)',1.5,.5,5,.5,'Tolerans (mrad)',2.5,.5,8,.5,'|Sapma| ≤ {T} mrad');
bnNone('e582','☄️ Mikro-Meteorid Kalkanı','N yörünge turunun her birinde p olasılıkla küçük çarpma uyarısı alınır; tüm turlar temiz mi?','Tur sayısı N',14,3,30,'Uyarı p',.03,'Tüm turlar temiz');
poTail('e583','🌌 Kozmik Işın Bit Çevrimi','Günde ortalama λ bellek biti düzeltme koduyla onarılır (Poisson); günde en az K onarım olur mu?','λ (onarım/gün)',3,.5,8,'En az K onarım',4,'En az {K} onarım');
kCheck3('e584','🚀 Üçlü Uçuş Bilgisayarı Oylaması','Her bilgisayar komutu p olasılıkla hatasız işler (3 katman); N manevranın hepsi onaylanır mı?','Bilgisayar p',.88,'Manevra N',5,'Tüm manevralar onaylı');
bnAll('e585','🔋 Ay Gezgini Gece Bataryası','N ısıtıcı devrenin her biri p olasılıkla donmayı önler; tüm devreler görevini yapar mı?','Devre N',8,2,16,'Başarı p',.95,'Tüm devreler çalışır');
geEq('e586','🔭 İlk Temiz Görüntü Penceresi','Her geçişte bulutsuz pencere yakalama olasılığı p; ilk temiz çekim tam K. geçişte mi olur?','Temiz hava p',.45,'Geçiş K',2,10,'İlk temiz çekim {K}. geçişte');

/* 37) Gözlemsel Astronomi ve Teleskop Planlama (e587-e596) */
bnTail('e587','🔭 Açık Gökyüzü Gözlem Geceleri','N planlı gecenin her biri p olasılıkla astronomik gözleme açıktır; en az K gece gözlem yapılır mı?','Planlı gece N',14,4,30,'Açık gök p',.72,'En az K gece',10,'En az {K} gece açık');
nmGe('e588','✨ Atmosferik Görüş Keskinliği','Gözlem puanı Normal(μ, σ) değerindedir; yüksek çözünürlük eşiği H aşılır mı?','Ortalama μ',78,50,95,2,'Sapma σ',6,2,15,1,'Eşik H',75,50,95,2,'Kalite ≥ {H}');
poEq('e589','🌠 Meteor Yağmuru Saati','Saatte ortalama λ parlak göktaşı gözlenir (Poisson); bir saatte tam K göktaşı sayılır mı?','λ (meteor/saat)',4,.5,10,'Tam K meteor',4,'Tam {K} meteor');
hyAny('e590','🪐 Ötegezegen Aday Taraması','N yıldız adayının K tanesinde geçiş sinyali var; M yıldız incelenince en az biri bulunur mu?','Aday N',36,10,60,'Sinyalli K',4,'İncelenen M',8,'En az bir sinyal bulunur');
ser2('e591','🪞 Adaptif Optik ve Kamera Uyumu','Ayna düzeltici P₁ ve soğutmalı sensör P₂ bağımsız çalışır; ikisi birden kesintisiz kayıt alır mı?','Optik p₁',.94,'Sensör p₂',.95,'Kayıt kesintisiz sürer');
exGe('e592','🌃 Karanlık Gökyüzü Penceresi','Ay doğmadan önceki zifiri karanlık süresi ortalama L saattir (üstel); en az T saat sürer mi?','Ortalama L (saat)',3,1,10,.5,'Hedef T (saat)',3.5,1,12,.5,'En az {T} saat karanlık');
bnNone('e593','💡 Işık Kirliliği Sızması','N gözlem karesinin her birinde p olasılıkla uydu izi görünür; tüm kareler izsiz çıkar mı?','Kare N',10,2,24,'İz olasılığı p',.06,'Tüm kareler izsiz');
nmTol('e594','⏱️ Atomik Zaman Damgası Sapması','Teleskop saat farkı Normal(0, σ) ms’dir; eşzamanlı gözlem aralığı ±tol ms içinde mi?','Sapma σ (ms)',2,.5,6,.5,'Tolerans (ms)',3.5,.5,10,.5,'|Sapma| ≤ {T} ms');
unifRatio('e595','🌙 Yeni Ay Gözlem Payı','Ay döngüsünde A gece derin uzay için ideal, B gece parlak fazdır; rastgele gecede derin uzay ideal mi?','İdeal gece A',12,3,20,1,'Parlak gece B',16,4,25,1,'Derin uzay ideal');
agr2('e596','👩‍🔬 Çift Astronom Sınıflaması','İki gökbilimci galaksi türünü P₁ ve P₂ olasılıkla doğru belirler; ikisi aynı sınıfta buluşur mu?','1. uzman p₁',.91,'2. uzman p₂',.87,'İki uzman uyuşur');

/* 38) Modern Fizik, Fotonlar ve Çekirdek (e597-e606) */
poEq('e597','⚛️ Foton Sayacı Deneyi','Milisaniyede ortalama λ foton dedektöre çarpar (Poisson); bir aralıkta tam K foton sayılır mı?','λ (foton/ms)',3,.5,9,'Tam K foton',3,'Tam {K} foton');
exLe('e598','⏳ Kararlı İzotop Yarılanma Gözlemi','Seçilen parçacığın bozunma süresi ortalama L birimdir (üstel); en çok T sürede bozunur mu?','Ortalama L',5,1,15,1,'Sınır T',6,1,20,1,'En çok {T} sürede bozunur');
bnTail('e599','🔦 Çift Yarık Foton Yakalama','N fotonun her biri p olasılıkla merkez aydınlık bandına düşer; en az K foton merkezde mi?','Foton N',16,4,30,'Merkez bandı p',.65,'En az K foton',10,'En az {K} foton merkezde');
nmTol('e600','🧲 Manyetik Alan Homojenliği','Bobin alanı sapması Normal(0, σ) mT’dır; deney toleransı ±tol mT içinde mi?','Sapma σ (mT)',1.2,.2,4,.2,'Tolerans (mT)',2,.5,6,.5,'|Sapma| ≤ {T} mT');
par2('e601','🔬 Çift Dedektör Tetiklemesi','Üst ve alt sintilatör dedektörlerin algılama olasılığı P₁ ve P₂; en az biri parçacığı görür mü?','Üst p₁',.93,'Alt p₂',.9,'En az bir dedektör görür');
bnNone('e602','❄️ Süperiletken Soğutma Koruma','N sensörün her birinde p olasılıkla ısıl dalgalanma olur; hiç dalgalanma olmaz mı?','Sensör N',12,3,25,'Dalgalanma p',.03,'Hiç dalgalanma yok');
hyDist('e603','🧪 Standart Optik Filtre Kutusu','Kutudaki N filtrenin K tanesi dar bantlıdır; M filtre seçilince kaçı dar bantlı olur?','Filtre N',24,8,45,'Dar bant K',10,'Seçilen M',5);
nmMean('e604','⚖️ Planck Sabiti Öğrenci Ölçümü','M LED ölçümünün rastgele hatası Normal(0, σ) birimdir; ortalama hatanın |değeri| ≤ tol kalır mı?','Ölçüm M',6,1,20,'Sapma σ',.8,.2,3,.2,'Tolerans',.5,.1,2,.1,'|Ortalama hata| ≤ {T}');
geEq('e605','💫 İlk Kozmik Müon Tespiti','Her ölçüm penceresinde müon yakalama olasılığı p; ilk müon tam K. pencerede mi yakalanır?','Yakalama p',.35,'Pencere K',2,10,'İlk müon {K}. pencerede');
bnAll('e606','🔋 Lazer Güç Kararlılığı','N darbenin her biri p olasılıkla hedef enerjide ateşlenir; tüm darbeler kararlı mı?','Darbe N',10,2,20,'Kararlılık p',.94,'Tüm darbeler kararlı');

/* 39) Analitik Kimya ve Çözelti Laboratuvarı (e607-e616) */
nmTol('e607','⚗️ Titrasyon Hacim Hassasiyeti','Büret okuma sapması Normal(0, σ) mL’dir; laboratuvar toleransı ±tol mL içinde mi?','Sapma σ (mL)',.15,.05,.5,.05,'Tolerans (mL)',.25,.05,.8,.05,'|Sapma| ≤ {T} mL');
hyDist('e608','🧪 Kalite Numunesi Seçimi','Raftaki N şişenin K tanesi tampon çözeltidir; M şişe alınınca kaçı tampon çıkar?','Şişe N',24,8,45,'Tampon K',10,'Alınan M',6);
bnTail('e609','🔬 pH Metre Kalibrasyon Başarısı','N laboratuvar grubunun her biri p olasılıkla pH 7.00’ı doğru kalibre eder; en az K grup başarılı mı?','Grup N',12,3,25,'Başarı p',.85,'En az K grup',10,'En az {K} grup başarılı');
nmMean('e610','⚖️ Analitik Terazi Tekrar Ölçümü','M tartım hatası Normal(0, σ) mg’dır; ortalama ölçüm |hatası| ≤ tol mg içinde mi?','Tartım M',5,1,20,'Sapma σ (mg)',.4,.1,1.5,.1,'Tolerans (mg)',.3,.05,1,.05,'|Ortalama hata| ≤ {T} mg');
bnNone('e611','🧫 Reaktif Saflık Denetimi','N tüpün her birinde p olasılıkla eser kirlilik çıkabilir; tüm tüpler saf kalır mı?','Tüp N',15,3,30,'Kirlilik p',.02,'Tüm tüpler saf');
exLe('e612','⏱️ Tepkime Dengeye Ulaşma Süresi','Çözelti renk dönüşümü ortalama L dakikadır (üstel); en çok T dakikada dengeye gelir mi?','Ortalama L (dk)',4,1,15,1,'Sınır T (dk)',6,1,20,1,'En çok {T} dk sürer');
ser2('e613','🌬️ Çeker Ocak ve Dedektör Güvenliği','Havalandırma P₁ ve gaz sensörü P₂ bağımsız çalışır; laboratuvar çift güvenlikte kalır mı?','Havalandırma p₁',.97,'Sensör p₂',.96,'Çift güvenlik aktif');
poTail('e614','💧 Damla Sayacı İstatistikleri','Saniyede ortalama λ damla düşer (Poisson); bir saniyede en az K damla sayılır mı?','λ (damla/sn)',3,.5,8,'En az K damla',4,'En az {K} damla');
hyAny('e615','🔎 Yanlış Etiketli Şişe Tespiti','N şişeden K tanesinin etiketi solmuştur; M şişe kontrol edilince en az biri bulunur mu?','Şişe N',32,10,60,'Soluk K',4,'Kontrol M',6,'En az biri bulunur');
bnAll('e616','🧼 Cam Malzeme Sterilizasyonu','N deney balonunun her biri p olasılıkla kurutma testini geçer; tüm balonlar temiz mi?','Balon N',9,2,18,'Temiz p',.94,'Tüm balonlar temiz');

/* 40) Malzeme Bilimi ve Kristal Yapılar (e617-e626) */
bnTail('e617','💎 Yarı İletken Plaka Verimi','N silikon plakanın her biri p olasılıkla A sınıfı saflıktadır; en az K plaka A sınıfı mı?','Plaka N',16,4,30,'A sınıfı p',.82,'En az K plaka',13,'En az {K} plaka A sınıfı');
nmGe('e618','🔩 Çelik Çekme Dayanımı','Numune dayanımı Normal(μ, σ) MPa’dır; mühendislik şartnamesi H aşılır mı?','Ortalama μ (MPa)',520,400,700,10,'Sapma σ',25,5,60,5,'Şartname H',490,400,700,10,'Dayanım ≥ {H} MPa');
hyDist('e619','🧱 Biyobozunur Polimer Testi','N numunenin K tanesi bitkisel nişasta bazlı; M numune seçilince kaçı nişasta bazlı olur?','Numune N',26,8,45,'Bitkisel K',14,'Seçilen M',6);
bnNone('e620','🔬 Grafen Katman Kusursuzluğu','N nanometre karenin her birinde p olasılıkla boşluk kusuru vardır; tüm alan kusursuz mu?','Alan N',12,2,25,'Kusur p',.03,'Tüm alan kusursuz');
exGe('e621','🔥 Termal Yalıtım Dayanıklılığı','Malzemenin yüksek ısıyı tutma süresi ortalama L dakikadır (üstel); en az T dakika korur mu?','Ortalama L (dk)',45,10,120,5,'Hedef T (dk)',30,10,120,5,'En az {T} dk korur');
nmTol('e622','📏 İnce Film Kaplama Kalınlığı','Kaplama kalınlık sapması Normal(0, σ) nm’dir; hedef tolerans ±tol nm içinde mi?','Sapma σ (nm)',3,.5,10,.5,'Tolerans (nm)',5,1,15,1,'|Sapma| ≤ {T} nm');
par2('e623','🛡️ Çift Katmanlı Korozyon Boyası','Astar tabaka P₁ ve son kat P₂ olasılıkla nemi engeller; yüzey korunur mu?','Astar p₁',.91,'Son kat p₂',.89,'Yüzey korunur');
poMax('e624','⚙️ Alaşım Gözenek Sınırı','Santimetrekarede ortalama λ mikro gözenek görülür (Poisson); en çok K gözenek çıkar mı?','λ (gözenek/cm²)',2,.5,7,'Sınır K',3,'En çok {K} gözenek');
bnAll('e625','♻️ Geri Dönüştürülmüş Alüminyum','N döküm külçesinin her biri p olasılıkla sertifikayı geçer; tümü sertifika alır mı?','Külçe N',8,2,16,'Geçme p',.93,'Tümü sertifika alır');
agr2('e626','🔎 İki Mikroskop Uzmanı Uyumu','İki malzeme mühendisi kristal sınırını P₁ ve P₂ olasılıkla doğru okur; aynı sonuca varırlar mı?','1. mühendis p₁',.9,'2. mühendis p₂',.88,'İki mühendis uzlaşır');

/* 41) Jeoloji, Deprem Mühendisliği ve Maden Bilimi (e627-e636) */
par2('e627','📡 Çift Sismograf İstasyonu','Doğu ve batı sismograflarının P₁ ve P₂ olasılıkla sarsıntıyı kaydetmesi; olay kayda geçer mi?','Doğu p₁',.95,'Batı p₂',.93,'En az biri kaydeder');
bnTail('e628','🏗️ Sismik İzolatör Denetimi','N yapısal izolatörün her biri p olasılıkla tam yük testini geçer; en az K izolatör geçer mi?','İzolatör N',16,4,32,'Geçme p',.92,'En az K izolatör',14,'En az {K} izolatör geçer');
nmGe('e629','🪨 Zemin Taşıma Gücü','Temel zemin basıncı Normal(μ, σ) kPa’dır; güvenli yapı eşiği H aşılır mı?','Ortalama μ (kPa)',260,150,450,10,'Sapma σ',30,5,80,5,'Eşik H (kPa)',220,150,450,10,'Güç ≥ {H} kPa');
hyDist('e630','⛰️ Kayaç Karot Örneklemesi','Alınan N karotun K tanesi kireçtaşı tabakası; M karot incelenince kaçı kireçtaşı çıkar?','Karot N',30,10,50,'Kireçtaşı K',12,'İncelenen M',6);
exLe('e631','⚡ P-Dalgası Erken Uyarı İletimi','Sismik uyarının şehir merkezine iletim süresi ortalama L sn’dir (üstel); en çok T sn’de ulaşır mı?','Ortalama L (sn)',1.5,.5,5,.5,'Sınır T (sn)',2.5,.5,8,.5,'En çok {T} sn ulaşım');
bnAll('e632','🏠 Okul Binası Güçlendirme','N kolonun her biri p olasılıkla yönetmelik dayanımını sağlar; tüm kolonlar uygun mu?','Kolon N',10,2,20,'Uygunluk p',.96,'Tüm kolonlar uygun');
poMax('e633','🌋 Jeotermal Kuyu Basınç Artışı','Ayda ortalama λ bakım uyarısı gelir (Poisson); ayda en çok K uyarı çıkar mı?','λ (uyarı/ay)',1.5,.5,6,'Sınır K',2,'En çok {K} uyarı');
nmTol('e634','📐 Eğimölçer (İnklinometre) Sapması','Şev izleme sapması Normal(0, σ) mm’dir; alarm eşiği ±tol mm içinde kalır mı?','Sapma σ (mm)',1.5,.5,5,.5,'Tolerans (mm)',3,.5,8,.5,'|Sapma| ≤ {T} mm');
bnNone('e635','⛏️ Tünel Havalandırma Arızası','N tünel fanının her birinde p olasılıkla bakım duruşu olur; tüm fanlar kesintisiz döner mi?','Fan N',10,2,20,'Duruş p',.02,'Tüm fanlar kesintisiz');
geEq('e636','💧 İlk Tatlı Su Akiferi Sondajı','Her sondaj noktasının temiz akifere denk gelme olasılığı p; ilk başarı tam K. sondajda mı?','Akifer p',.3,'Sondaj K',2,10,'İlk akifer {K}. sondajda');

/* 42) Mekanik Güvenilirlik ve Endüstriyel Kalite (e637-e646) */
ser2('e637','⚙️ Çift Aşamalı Fren Güvenliği','Hidrolik hat P₁ ve elektronik kontrol P₂ bağımsız çalışır; iki aşama da aktif mi?','Hidrolik p₁',.96,'Elektronik p₂',.97,'İki aşama aktif');
bnTail('e638','🔩 Hassas Cıvata Tork Kontrolü','N bağlantının her biri p olasılıkla ideal torktadır; en az K bağlantı ideal mi?','Bağlantı N',20,5,35,'İdeal p',.9,'En az K ideal',18,'En az {K} bağlantı ideal');
nmTol('e639','📏 CNC Torna Mil Çapı','Üretilen mil çap hatası Normal(0, σ) μm’dir; kalite toleransı ±tol μm içinde mi?','Sapma σ (μm)',4,1,12,1,'Tolerans (μm)',7,1,20,1,'|Hata| ≤ {T} μm');
hyAny('e640','🔍 Parti Kontrolünde Hatalı Parça','N parçalı kutuda K hatalı parça var; M parça seçilince en az bir hatalı yakalanır mı?','Parça N',40,10,70,'Hatalı K',3,'Seçilen M',7,'En az bir hatalı bulunur');
exGe('e641','⏱️ Rulman Yağlama Aralığı','Rulman bakım gereksinimi ortalama L yüz saattir (üstel); en az T yüz saat sorunsuz çalışır mı?','Ortalama L',12,2,30,1,'Hedef T',10,2,35,2,'En az {T} birim çalışır');
bnMax('e642','🏭 Montaj Hattı Yeniden İşlem','N ürünün her birinde p olasılıkla yeniden parlatma gerekir; en çok K üründe gerekir mi?','Ürün N',15,4,30,'Parlatma p',.12,'En çok K ürün',2,'En çok {K} ürün');
par2('e643','🛡️ Acil Durdurma Çift Devresi','Ana acil stop P₁ ve ışık perdesi P₂ sensörlerinden en az biri tehlikeyi durdurur mu?','Stop p₁',.98,'Perde p₂',.96,'En az biri durdurur');
poTail('e644','🤖 Kaynak Robotu Kalite Denetimi','Vardiyada ortalama λ otomatik kontrol sinyali üretilir (Poisson); en az K kontrol yapılır mı?','λ (kontrol/vardiya)',5,1,12,'En az K kontrol',6,'En az {K} kontrol');
kCheck3('e645','🔧 Üçlü Yedekli Vana Sistemi','Her vana basıncı p olasılıkla kapatır (3 vana); N test döngüsünün tamamı güvenli mi?','Vana p',.9,'Döngü N',5,'Tüm döngüler güvenli');
bnAll('e646','📦 Geri Dönüşümlü Palet Sağlamlığı','N ahşap paletin her biri p olasılıkla yük testini geçer; tüm paletler sağlam mı?','Palet N',8,2,18,'Sağlam p',.94,'Tüm paletler sağlam');

/* 43) Metroloji, Kalibrasyon ve Hassas Ölçüm (e647-e656) */
nmMean('e647','📏 Çoklu Lazer Mesafe Ölçümü','M bağımsız lazer okumasının hatası Normal(0, σ) mm’dir; ortalamanın |hatası| ≤ tol mm kalır mı?','Okuma M',6,1,25,'Sapma σ (mm)',1.5,.2,5,.2,'Tolerans (mm)',1,.2,4,.2,'|Ortalama hata| ≤ {T} mm');
nmTol('e648','⚖️ Referans Kütle Doğrulaması','Kalibrasyon ağırlığı sapması Normal(0, σ) mg’dır; sertifika sınırı ±tol mg içinde mi?','Sapma σ (mg)',.5,.1,2,.1,'Sınır (mg)',1,.2,4,.2,'|Sapma| ≤ {T} mg');
bnTail('e649','🌡️ Termometre Kalibrasyon Partisi','N dijital termometrenin her biri p olasılıkla standart banyoda geçer; en az K cihaz geçer mi?','Cihaz N',16,4,30,'Geçme p',.88,'En az K cihaz',14,'En az {K} cihaz geçer');
hyDist('e650','🔬 Standart Pipet Denetimi','Labdaki N pipetin K tanesi 2026 kalibreli; M pipet seçilince kaçı yeni kalibreli çıkar?','Pipet N',28,8,50,'Kalibreli K',20,'Seçilen M',6);
agr2('e651','🧭 Çift Sensör Sıcaklık Uyumu','İki referans termokupl P₁ ve P₂ olasılıkla doğru bandı raporlar; ikisi aynı kararı verir mi?','1. sensör p₁',.94,'2. sensör p₂',.92,'İki sensör uyuşur');
bnNone('e652','⏱️ Kronometre Kayma Kontrolü','N hakem saatinin her birinde p olasılıkla sapma saptanır; tüm saatler senkron mu?','Saat N',10,2,20,'Sapma p',.03,'Tüm saatler senkron');
exLe('e653','⚡ Kalibrasyon Odası Denge Süresi','Ölçüm odası neminin sabitlenmesi ortalama L dk sürer (üstel); en çok T dk’da dengelenir mi?','Ortalama L (dk)',15,5,45,5,'Sınır T (dk)',20,5,60,5,'En çok {T} dk sürer');
poEq('e654','📊 Günlük Yeniden Kalibrasyon Sayısı','Günde ortalama λ cihaz yeniden kalibre edilir (Poisson); bir günde tam K cihaz ayarlanır mı?','λ (cihaz/gün)',3,.5,8,'Tam K cihaz',3,'Tam {K} cihaz');
bnAll('e655','📐 Kumpas Sıfır Ayar Kontrolü','N dijital kumpasın her biri p olasılıkla sıfır noktasını korur; hepsi sıfırda mı?','Kumpas N',8,2,18,'Koruma p',.95,'Tüm kumpaslar doğru');
unifPick('e656','🏷️ Rastgele Standart Numune Seçimi','N ölçüm bloğundan K tanesi birincil standart; rastgele seçilen blok birincil standart mı?','Blok N',20,5,50,'Birincil K',5,'Birincil standart seçilir');

/* 44) Okul, Öğrenme ve Kütüphane Bilimi (e657-e666) */
bnTail('e657','📚 Haftalık Okuma Kulübü Hedefi','Sınıftaki N öğrencinin her biri p olasılıkla haftalık kitabını bitirir; en az K öğrenci bitirir mi?','Öğrenci N',20,5,35,'Bitirme p',.75,'En az K öğrenci',15,'En az {K} öğrenci bitirir');
hyDist('e658','📖 Kütüphane Bilim Rafı Seçimi','Raftaki N kitabın K tanesi popüler bilim eseri; M kitap ödünç alınınca kaçı popüler bilim olur?','Kitap N',30,10,50,'Bilim K',12,'Ödünç M',6);
bnWeek('e659','🗓️ Günlük 20 Dakika Okuma Alışkanlığı','Her gün p olasılıkla okuma rutinine uyulur; haftada en az K gün okuma yapılır mı?','Günlük uyum p',.7,'En az K gün',5,'Haftada ≥ {K} gün okuma');
exLe('e660','💻 Kütüphane Bilgisayar Sırası','Bilgisayar kullanım süresi ortalama L dakikadır (üstel); en çok T dakikada sıra gelir mi?','Ortalama L (dk)',20,5,60,5,'Bekleme T (dk)',25,5,75,5,'En çok {T} dk sürer');
nmGe('e661','📝 Kavram Haritası Puanı','Etkinlik başarı puanı Normal(μ, σ) değerindedir; ustalık eşiği H aşılır mı?','Ortalama μ',76,40,95,2,'Sapma σ',9,2,20,1,'Eşik H',70,40,95,2,'Puan ≥ {H}');
derange('e662','🎁 Kitap Değiş Tokuş Günü','N öğrenci masaya kitap bırakıp rastgele alır; kimse kendi bıraktığı kitabı geri almaz mı?','Öğrenci N',7,2,10,'Kimse kendi kitabını almaz');
bnAll('e663','🔖 Ödünç Kitap Zamanında İade','N öğrencinin her biri p olasılıkla kitabı gününde getirir; tüm kitaplar zamanında döner mi?','Öğrenci N',10,2,20,'Zamanında p',.9,'Tüm kitaplar zamanında');
poMax('e664','🏛️ Sessiz Etüt Salonu Kapı Girişi','Saatte ortalama λ sessizlik uyarısı gerekir (Poisson); saatte en çok K uyarı olur mu?','λ (uyarı/saat)',2,.5,7,'En çok K uyarı',3,'En çok {K} uyarı');
pair2('e665','🤝 Kütüphane Proje Eşleşmesi','2N öğrenci rastgele N eşe ayrılır; iki yakın çalışma arkadaşı aynı grupta eşleşir mi?','Çift sayısı N',8,2,20,'Aynı eşte olurlar');
unifRatio('e666','🪑 Kütüphane Pencere Kenarı Masa','Salonda A pencere kenarı, B iç bölüm masası var; rastgele boşalan masa pencere kenarı mı?','Pencere A',14,2,30,1,'İç masa B',22,2,40,1,'Pencere kenarı boşalır');

/* 45) Bilim Fuarı, Araştırma ve Açık Bilim (e667-e676) */
bnTail('e667','🔬 Bilim Fuarı Poster Onayı','N öğrenci projesinin her biri p olasılıkla ilk incelemede etik onayı alır; en az K proje geçer mi?','Proje N',18,4,32,'Onay p',.85,'En az K proje',15,'En az {K} proje geçer');
agr2('e668','👩‍🔬 Çift Hakem Değerlendirmesi','İki bağımsız hakem aynı araştırmayı P₁ ve P₂ olasılıkla doğru değerlendirir; kararları uyuşur mu?','1. hakem p₁',.86,'2. hakem p₂',.84,'İki hakem uyuşur');
hyAny('e669','🧪 Açık Veri Tekrarlanabilirliği','N makaleden K tanesinde kod eki çalışmıyor; M makale test edilince en az bir hata yakalanır mı?','Makale N',30,8,55,'Sorunlu K',4,'Test edilen M',6,'En az bir sorun bulunur');
nmMean('e670','📊 Tekrarlı Deney Ortalaması','M bağımsız tekrar ölçümünün rastgele hatası Normal(0, σ)’dır; ortalama |hatası| ≤ tol kalır mı?','Tekrar M',8,2,25,'Sapma σ',2,.2,6,.2,'Tolerans',1,.2,4,.2,'|Ortalama hata| ≤ {T}');
bnAll('e671','📜 Açık Kaynak Lisans Uyumu','N yazılım modülünün her biri p olasılıkla geçerli açık lisansa sahiptir; tüm paket uyumlu mu?','Modül N',9,2,18,'Lisans p',.95,'Tüm modüller uyumlu');
poTail('e672','💡 Öğrenci Buluş Atölyesi Fikirleri','Atölyede saatte ortalama λ prototip fikri sunulur (Poisson); saatte en az K fikir çıkar mı?','λ (fikir/saat)',4,.5,10,'En az K fikir',5,'En az {K} fikir');
exLe('e673','🖨️ 3B Yazıcı Prototip Baskısı','Parça baskı sonrası soğuma süresi ortalama L dakikadır (üstel); en çok T dakikada çıkar mı?','Ortalama L (dk)',12,2,35,2,'Sınır T (dk)',18,2,45,2,'En çok {T} dk sürer');
hyDist('e674','🧬 Biyoloji Fuarı Mikroskop Hazırlığı','N slaytın K tanesi bitki hücresi kesiti; M slayt seçilince kaçı bitki kesiti çıkar?','Slayt N',24,8,45,'Bitki K',12,'Seçilen M',6);
bnNone('e675','⚡ Poster Baskı Hatası Önleme','N posterin her birinde p olasılıkla renk kayması olur; tüm posterler hatasız basılır mı?','Poster N',14,3,30,'Hata p',.04,'Tüm posterler hatasız');
unifPick('e676','🏅 Jüri Rastgele Sunum Sırası','N ekip arasında K tanesi çevre temalı; kurada ilk sunum çevre temalı ekipten mi gelir?','Ekip N',25,5,50,'Çevre K',7,'Çevre temalı ekip ilk sunar');

/* 46) Akran Öğretimi ve İşbirlikçi Çalışma (e677-e686) */
bnTail('e677','🤝 Akran Mentörlüğü Katılımı','N mentörün her biri p olasılıkla haftalık görüşmeyi tamamlar; en az K görüşme gerçekleşir mi?','Mentör N',16,4,30,'Tamamlama p',.88,'En az K görüşme',14,'En az {K} görüşme');
pair2('e678','👥 Laboratuvar Eşleşmesi','2N öğrenci rastgele ikili masalara ayrılır; iki çalışkan arkadaş aynı masaya düşer mi?','Çift N',10,2,20,'Aynı masada olurlar');
roundAdj('e679','⭕ Yuvarlak Masa Tartışma Çemberi','N öğrenci yuvarlak masaya rastgele oturur; belirlenen iki kişi yan yana gelir mi?','Öğrenci N',10,4,24,'İki kişi yan yana oturur');
orderAdj('e680','🚶 Sıralı Müze Gezisi Eşliği','N öğrenci tek sıra dizilir; iki sınıf arkadaşı art arda sırada bulunur mu?','Öğrenci N',12,4,30,'İki arkadaş art arda');
derange('e681','✍️ Akran Geri Bildirim Eşleştirmesi','N öğrencinin ödevleri rastgele dağıtılır; kimse kendi ödevini puanlamak zorunda kalmaz mı?','Öğrenci N',7,2,10,'Kimseye kendi ödevi düşmez');
bnAll('e682','🎯 Grup Sunumu Zaman Uyumu','N konuşmacının her biri p olasılıkla süresine uyar; grup sunumu tam vaktinde biter mi?','Konuşmacı N',5,2,12,'Zaman uyumu p',.85,'Tamamı vaktinde biter');
hyDist('e683','🧩 Karma Grup Becerisi','N öğrencinin K tanesi kodlama biliyor; M kişilik proje ekibi seçilince kaçı kodlama bilir?','Öğrenci N',28,8,50,'Kodlama K',12,'Ekip M',5);
meetWin('e684','🕒 Ortak Çalışma Odası Buluşması','İki öğrenci T dakikalık aralıkta rastgele gelir ve W dakika bekler; aynı anda buluşurlar mı?','Aralık T (dk)',60,20,120,'Bekleme W (dk)',15,'Aynı anda buluşurlar');
bday('e685','📅 Doğum Günü Kutlama Çakışması','N kişilik çalışma grubunda en az iki kişinin M günden aynı güne denk gelmesi olasılığı nedir?','Gün M',365,30,365,'Öğrenci N',23,5,60,'En az iki doğum günü aynı');
allSlots('e686','🎨 4 Farklı Rolün Dağılımı','N öğrenci K farklı proje rolünden birini rastgele seçer; tüm roller en az bir kez seçilir mi?','Rol K',4,'Öğrenci N',8,'Tüm roller dolar');

/* 47) Müzik Teorisi, Ritim ve Akustik (e687-e696) */
bnTail('e687','🎵 Koro Akort Doğruluğu','N koristin her biri p olasılıkla giriş notasını tam frekansta söyler; en az K korist doğru söyler mi?','Korist N',20,5,35,'Doğru nota p',.9,'En az K korist',18,'En az {K} korist doğru');
nmTol('e688','🎹 Piyano Akort Sapması','Akort frekans sapması Normal(0, σ) sent’tir; konser hassasiyeti ±tol sent içinde mi?','Sapma σ (sent)',2,.5,6,.5,'Tolerans (sent)',3.5,.5,10,.5,'|Sapma| ≤ {T} sent');
samePick('e689','🎼 İki Müzisyenin Rastgele Nota Seçimi','İki öğrenci N sesli gamdan birer nota seçer; ikisi aynı notayı seçer mi?','Nota N',7,4,12,'Aynı notayı seçerler');
diffPick('e690','🥁 Ritim Kalıbı Çeşitliliği','İki vuruşta N farklı ritim kalıbından rastgele seçilir; art arda farklı kalıp gelir mi?','Kalıp N',8,3,16,'İki kalıp farklı olur');
hyDist('e691','🎻 Yaylı Enstrüman Seçkisi','Kutudaki N partisyonun K tanesi çoksesli düzenleme; M partisyon çekilince kaçı çoksesli olur?','Partisyon N',24,8,45,'Çoksesli K',10,'Çekilen M',5);
poEq('e692','🎙️ Ses Stüdyosu Mikrofon Tıklaması','Dakikada ortalama λ akustik parazit oluşur (Poisson); bir dakikada tam K parazit duyulur mu?','λ (ses/dk)',2,.5,7,'Tam K ses',2,'Tam {K} parazit');
bnAll('e693','🎧 Konser Salonu Hoparlör Uyumu','N akustik kolonun her biri p olasılıkla gecikmesiz çalışır; tüm kolonlar senkron mu?','Kolon N',8,2,16,'Senkron p',.94,'Tüm kolonlar senkron');
exGe('e694','🔔 Diyapazon Titreşim Süresi','Çalan diyapazonun duyulur kalma süresi ortalama L sn’dir (üstel); en az T sn duyulur mı?','Ortalama L (sn)',12,3,30,1,'Süre T (sn)',10,2,35,2,'En az {T} sn duyulur');
noOverlap('e695','🎼 Prova Odası Çakışmazlığı','İki solist 1 saatlik aralıkta rastgele saat seçer ve d saat prova yapar; süreleri çakışmaz mı?','Prova süresi d',.2,'Prova saatleri çakışmaz');
bnNone('e696','🎶 Enstrüman Teli Kopma Riski','N konser parçasının her birinde p olasılıkla tel gevşer; tüm konser akort bozulmadan biter mi?','Parça N',12,3,24,'Gevşeme p',.02,'Tüm konser sorunsuz');

/* 48) Görsel Sanatlar, Renk ve Simetri (e697-e706) */
hyDist('e697','🎨 Doğal Pigment Kutusu','Kutudaki N pastel boyanın K tanesi toprak tonudur; M boya alınınca kaçı toprak tonu olur?','Boya N',24,8,45,'Toprak K',9,'Alınan M',6);
innerSq('e698','🖼️ Altın Çerçeve Merkez Bölgesi','10×10’luk tuvale rastgele konan nokta sol üst a×a’lık ana kompozisyon karesine düşer mi?','Kare kenarı a',5,'Nokta iç kareye düşer');
marginSq('e699','📐 Paspartu Kenar Boşluğu','Birim kare tuvalde rastgele konum d kenar boşluğu dışında ana resme denk gelir mi?','Kenar payı d',.15,'Ana resim alanına düşer');
ringHit('e700','🌀 Seramik Çarkı Halka Deseni','10 birimlik tabakta yarıçapları r₁ ve r₂ arasındaki renk kuşağına fırça darbesi gelir mi?','İç r₁',3,'Dış r₂',6,'Darbe halkaya düşer');
allSlots('e701','🌈 Tüm Ana Renklerin Kullanımı','N fırça darbesinin her biri K ana renkten rastgele seçilir; tüm ana renkler en az bir kez kullanılır mı?','Renk K',4,'Darbe N',7,'Tüm renkler kullanılır');
samePick('e702','🏺 İki Tasarımcının Motif Seçimi','İki seramikçi N geleneksel motiften birer tane seçer; aynı motifi seçerler mi?','Motif N',10,4,20,'Aynı motifi seçerler');
bnTail('e703','🖌️ Suluboya Kağıdı Nem Dengesi','N çalışma kağıdının her biri p olasılıkla dalgalanmadan kurur; en az K kağıt düz kalır mı?','Kağıt N',15,4,30,'Düz kuruma p',.82,'En az K kağıt',12,'En az {K} kağıt düz');
nmTol('e704','🎨 Renk Karışım Ton Hassasiyeti','Spektrofotometre renk sapması Normal(0, σ) ΔE’dir; baskı standardı ±tol ΔE içinde mi?','Sapma σ (ΔE)',1.2,.2,4,.2,'Tolerans (ΔE)',2,.5,6,.5,'|Sapma| ≤ {T} ΔE');
derange('e705','🖼️ Sergi Kürasyon Yerleşimi','N tablo rastgele N çerçeveye yerleştirilir; hiçbir tablo önceki eski çerçevesine konmaz mı?','Tablo N',6,2,10,'Hiçbiri eski yerinde değil');
bnAll('e706','🏛️ Galeri UV Işık Koruması','N vitrinin her biri p olasılıkla tam UV filtresiyle kaplıdır; tüm eserler tam korumalı mı?','Vitrin N',10,2,20,'Koruma p',.96,'Tüm eserler korumalı');

/* 49) Edebiyat, Dilbilim ve Şiir Örüntüleri (e707-e716) */
bnTail('e707','✒️ Şiir Dizesi Hece Uyumu','N öğrencinin yazdığı her dize p olasılıkla tam hece ölçüsündedir; en az K dize ölçülü mü?','Dize N',16,4,32,'Ölçü uyumu p',.8,'En az K dize',13,'En az {K} dize ölçülü');
hyDist('e708','📖 Çeviri Sözlük Örneklemi','N sözcüğün K tanesi köken olarak öz Türkçedir; M sözcük seçilince kaçı öz Türkçe olur?','Sözcük N',30,10,50,'Öz Türkçe K',18,'Seçilen M',6);
poMax('e709','✍️ Dizgi Tashih Okuması','Sayfada ortalama λ yazım hatası kalır (Poisson); sayfada en çok K hata kalır mı?','λ (hata/sayfa)',1.5,.5,6,'Sınır K',2,'En çok {K} hata');
agr2('e710','📚 Çift Editör Anlam Uyumu','İki editör cümle bağlamını P₁ ve P₂ olasılıkla doğru etiketler; ikisi aynı etikette buluşur mu?','1. editör p₁',.91,'2. editör p₂',.88,'İki editör uyuşur');
samePick('e711','🔤 Sesli Harf Eşleşmesi','İki kısa sözcük Türkçedeki N ünlü harften rastgele biriyle başlar; ikisi aynı ünlüyle başlar mı?','Ünlü sayısı N',8,4,10,'Aynı ünlüyle başlar');
diffPick('e712','📝 Kafiye Çeşitliliği','İki dörtlüğün bitiş hecesi N kafiye türünden rastgele seçilir; ikisi farklı kafiye olur mu?','Kafiye türü N',6,3,15,'İki dörtlük farklı kafiye');
bnNone('e713','📄 Makale İntihal Taraması','N kaynak atfının her birinde p olasılıkla biçim hatası oluşur; tüm atıflar kusursuz mu?','Atıf N',15,3,30,'Hata p',.03,'Tüm atıflar kusursuz');
exLe('e714','⏱️ Okuma Hızı ve Akıcılık','Bir sayfanın okunma süresi ortalama L dakikadır (üstel); en çok T dakikada biter mi?','Ortalama L (dk)',2,.5,6,.5,'Sınır T (dk)',3,.5,10,.5,'En çok {T} dk sürer');
unifPick('e715','🏛️ Dünya Edebiyatı Seçkisi','N eserin K tanesi çeviri klasik; rastgele seçilen kitap çeviri klasiklerden biri olur mu?','Eser N',32,8,60,'Klasik K',10,'Çeviri klasik seçilir');
run3('e716','🔤 Ardışık Üç Doğru Heceleme','N kelimelik diktede her kelime p olasılıkla doğru yazılır; en az 3 doğru art arda gelir mi?','Kelime N',10,3,16,'Doğru p',.7,'Art arda 3 doğru var');

/* 50) Müze, Arkeoloji ve Kültürel Miras (e717-e726) */
hyDist('e717','🏺 Kazı Alanı Çanak Çömlek Parçası','N buluntunun K tanesi bezemeli seramik; M buluntu incelenince kaçı bezemeli çıkar?','Buluntu N',30,10,50,'Bezemeli K',11,'İncelenen M',6);
bnTail('e718','🏛️ Taş Eser Restorasyon Sağlamlığı','N tarihi taşın her biri p olasılıkla ilk konsolidasyon testini geçer; en az K taş geçer mi?','Taş N',18,4,32,'Geçme p',.88,'En az K taş',16,'En az {K} taş geçer');
nmTol('e719','⏳ Radyokarbon Tarihlendirme Hassasiyeti','Yaş tahmin sapması Normal(0, σ) yıldır; arkeolojik pencere ±tol yıl içinde kalır mı?','Sapma σ (yıl)',35,10,100,5,'Tolerans (yıl)',60,15,150,5,'|Sapma| ≤ {T} yıl');
par2('e720','🌡️ Müze Vitrin Nem Koruması','Birincil nem alıcı P₁ ve yedek silika jel P₂ olasılıkla nemi tutar; eser kuru kalır mı?','Nem alıcı p₁',.94,'Silika p₂',.9,'En az biri korur');
hyAny('e721','📜 El Yazması Onarım Taraması','N varaktan K tanesinde mürekkep solması var; M varak açılınca en az bir solma bulunur mu?','Varak N',40,10,70,'Solmuş K',4,'Açılan M',7,'En az bir solma bulunur');
bnAll('e722','🔦 Sergi Salonu Güvenli Aydınlatma','N spot lambanın her biri p olasılıkla düşük lümen sınırındadır; tüm eserler güvenle aydınlanır mı?','Spot N',12,3,24,'Sınırda p',.95,'Tüm spotlar güvenli');
poMax('e723','📸 Müze Flaş Yasağı Uyumu','Saatte ortalama λ yanlışlıkla flaş açma uyarısı olur (Poisson); saatte en çok K uyarı olur mu?','λ (uyarı/saat)',1.5,.5,6,'En çok K uyarı',2,'En çok {K} uyarı');
unifRatio('e724','🗺️ Kazı Parseli Yer Altı Yapısı','Alan içinde A hektar duvar kalıntısı, B hektar doğal toprak var; rastgele sondaj duvar bulur mu?','Kalıntı A (ha)',3,1,12,1,'Toprak B (ha)',7,1,20,1,'Duvar kalıntısına denk gelir');
exGe('e725','🏛️ Sesli Rehber Batarya Ömrü','Müze sesli rehber cihazının şarjı ortalama L saattir (üstel); en az T saat kesintisiz çalışır mı?','Ortalama L (saat)',8,2,20,1,'Tur T (saat)',6,1,20,1,'En az {T} saat çalışır');
agr2('e726','🏺 Çift Arkeolog Dönem Tespiti','İki uzman buluntuyu P₁ ve P₂ olasılıkla doğru döneme tarihler; aynı dönemi işaretlerler mi?','1. uzman p₁',.89,'2. uzman p₂',.86,'İki uzman uyuşur');

/* 51) Spor Fair-Play, Atletizm ve Takım Dengesi (e727-e736) */
bnTail('e727','⚽ Fair-Play Yeşil Kart Puanı','N maçın her biri p olasılıkla centilmence faulsüz geçer; en az K maç yeşil kartlık mı?','Maç N',14,4,28,'Centilmen p',.82,'En az K maç',11,'En az {K} maç centilmen');
pair2('e728','🎾 Eşit Kura Çiftler Turnuvası','2N sporcu rastgele N çift olur; aynı okuldan gelen iki sporcu aynı takımda buluşur mu?','Çift N',8,2,20,'Aynı takımda olurlar');
nmLe('e729','🏃 400m Koşu Derecesi Hedefi','Atlet derecesi Normal(μ, σ) saniyedir; eleme barajı H saniyenin altında kalır mı?','Ortalama μ (sn)',52,44,65,1,'Sapma σ (sn)',1.4,.2,4,.2,'Baraj H (sn)',53,44,65,1,'Süre ≤ {H} sn');
bnAll('e730','🏊 Bayrak Yüzme Çıkış Senkronu','N yüzücünün her biri p olasılıkla çıkış hatası yapmadan suya atlar; tüm bayrak geçerli mi?','Yüzücü N',4,2,8,'Hatasısız p',.94,'Tüm çıkışlar geçerli');
hyDist('e731','🏀 Karma Basketbol Seçkisi','N oyuncunun K tanesi oyun kurucu; M oyuncu seçilince kaçı oyun kurucu çıkar?','Oyuncu N',20,6,40,'Kurucu K',6,'Seçilen M',5);
agr2('e732','🏁 Çift Çizgi Hakemi Kararı','İki hakem çizgi ihlalini P₁ ve P₂ olasılıkla doğru görür; aynı kararı verirler mi?','1. hakem p₁',.93,'2. hakem p₂',.91,'İki hakem uyuşur');
bnNone('e733','🩺 Sporcu Isınma Kas Koruma','N antrenman seansının her birinde p olasılıkla hafif kramp çıkar; tüm sezon krampsız mı?','Seans N',15,3,30,'Kramp p',.03,'Tüm sezon krampsız');
nmTol('e734','🎯 Okçuluk Yay Gerilim Tutarlılığı','Atış hızı sapması Normal(0, σ) m/s’dir; madalya tutarlılık bandı ±tol m/s içinde mi?','Sapma σ (m/s)',1.5,.2,5,.2,'Tolerans (m/s)',2.5,.5,8,.5,'|Sapma| ≤ {T} m/s');
exLe('e735','🚴 Bisiklet Mola Lastik Değişimi','Yol yardım ekibinin lastik değişimi ortalama L sn’dir (üstel); en çok T sn’de biter mi?','Ortalama L (sn)',25,10,60,5,'Hedef T (sn)',35,10,90,5,'En çok {T} sn sürer');
unifPick('e736','🏅 Adil Kulvar Kura Çekimi','N kulvardan K tanesi orta hızlı kulvar; rastgele kurada sporcuya orta kulvar çıkar mı?','Kulvar N',8,4,12,'Orta kulvar K',4,'Orta kulvar gelir');

/* 52) Doğa Sporları, Dağcılık ve Güvenlik (e737-e746) */
ser2('e737','🧗 Çift Emniyet Ankraj Sistemi','Ana sikke P₁ ve yedek takoz P₂ bağımsızdır; iki ankraj da yükü güvenle taşır mı?','Ana ankraj p₁',.98,'Yedek ankraj p₂',.97,'İki ankraj da sağlam');
par2('e738','📻 Dağ Telsizi ve Uydu Habercisi','VHF telsiz P₁ ve uydu SOS P₂ olasılıkla bağlantı kurar; ekip dışarıyla haberleşir mi?','Telsiz p₁',.85,'Uydu p₂',.96,'En az biri bağlanır');
bnAll('e739','🥾 Kış Yürüyüşü Ekipman Kontrolü','N yürüyüşçünün her biri p olasılıkla tam termal donanımlıdır; tüm ekip hazır mı?','Kişi N',8,2,16,'Tam donanım p',.92,'Tüm ekip tam donanımlı');
exGe('e740','🔦 Kafa Lambası Pil Ömrü','Kafa lambası yüksek modda ortalama L saat yanar (üstel); gece inişi T saat boyunca yanar mı?','Ortalama L (saat)',7,2,20,1,'İniş T (saat)',6,1,20,1,'En az {T} saat yanar');
nmLe('e741','⛺ Kamp Kurma Rüzgâr Hızı','Geçit rüzgâr hızı Normal(μ, σ) km/sa’tir; güvenli çadır sınırı H altında kalır mı?','Ortalama μ (km/sa)',28,10,55,2,'Sapma σ',6,1,15,1,'Sınır H',35,10,60,2,'Rüzgâr ≤ {H}');
hyDist('e742','🎒 İlk Yardım Çantası Kontrolü','N grup çantasının K tanesi su geçirmez kılıflı; M çanta kontrol edilince kaçı kılıflı çıkar?','Çanta N',18,6,35,'Kılıflı K',12,'Kontrol M',5);
bnNone('e743','🗺️ Rota İşaret Taşları Kaybı','N kilometre taşının her birinde p olasılıkla kar örtüsü vardır; tüm parkur işaretli kalır mı?','İşaret N',12,3,25,'Örtülme p',.05,'Tüm işaretler görünür');
poMax('e744','🏔️ Patika Taş Düşme Gözlemi','Saatte ortalama λ küçük taş sesi duyulur (Poisson); saatte en çok K ses olur mu?','λ (ses/saat)',1.5,.5,6,'Sınır K',2,'En çok {K} ses');
bnTail('e745','🚣 Nehir Kano Kask ve Yelek Uyumu','N sporcunun her biri p olasılıkla kask tokasını kilitli tutar; en az K sporcu tam uyumlu mu?','Sporcu N',14,4,28,'Tam uyum p',.94,'En az K sporcu',13,'En az {K} sporcu uyumlu');
meetWin('e746','🧭 Zirve Kontrol Noktası Buluşması','İki yürüyüş ekibi T dk pencerede rastgele varır ve W dk bekler; noktada karşılaşırlar mı?','Pencere T (dk)',60,20,120,'Bekleme W (dk)',15,'İki ekip buluşur');

/* 53) Zekâ Oyunları, Strateji ve Turnuva Adaleti (e747-e756) */
pair2('e747','♟️ Satranç Okul Turnuvası Eşleşmesi','2N satranç öğrencisi rastgele eşleşir; aynı sınıftan iki arkadaş 1. turda eşleşir mi?','Masa N',8,2,20,'1. turda eşleşirler');
bnTail('e748','🧩 Tangram Bulmaca Hızı','N öğrencinin her biri p olasılıkla tangramı 3 dakikada çözer; en az K öğrenci çözer mi?','Öğrenci N',16,4,30,'Çözme p',.72,'En az K öğrenci',11,'En az {K} öğrenci çözer');
samePick('e749','🎲 Adil İki Zarın Eşit Gelmesi','İki adil N yüzlü çokyüzlü atılır; ikisi aynı sayıyı gösterir mi?','Yüz sayısı N',6,4,20,'İki yüz eşit gelir');
diffPick('e750','🧩 İki Takımın Farklı Renk Seçmesi','İki zekâ takımı N takım renginden rastgele seçer; farklı renkler seçerler mi?','Renk N',6,3,15,'Farklı renk seçilir');
hyDist('e751','🃏 Mantık Kartı Destesi (Eğitsel)','N mantık kartının K tanesi geometri sorusu; M kart çekilince kaçı geometri olur?','Kart N',24,8,45,'Geometri K',10,'Çekilen M',5);
unifPick('e752','⏱️ İsviçre Sistemi Başlangıç Rengi','N eşleşmeden K tanesi beyaz taş hakkı kazanan kıdemli grup; kurada ilk çekilen beyaz olur mu?','Eşleşme N',20,4,40,'Beyaz K',10,'Beyaz taş çekilir');
bnAll('e753','⏳ Satranç Saati Pil Güvenilirliği','N masa saatinin her biri p olasılıkla turnuvayı sorunsuz bitirir; tüm masalar kesintisiz mi?','Saat N',10,2,20,'Sorunsuz p',.96,'Tüm saatler sorunsuz');
derange('e754','🔄 Akran Bulmaca Değişimi','N öğrenci kendi hazırladığı mantık bulmacasını masaya koyup rastgele alır; kimse kendi sorusunu almaz mı?','Öğrenci N',6,2,10,'Kimse kendi sorusunu almaz');
run3('e755','🧠 Üst Üste Üç Mantık Sorusu','N aşamalı zekâ yarışında her aşamayı p olasılıkla geçersin; arka arkaya 3 aşama geçilir mi?','Aşama N',10,3,16,'Geçme p',.65,'Art arda 3 başarı');
agr2('e756','⚖️ Çift Turnuva Hakemi Kararı','İki masa hakemi saat kuralı ihlalini P₁ ve P₂ olasılıkla doğru saptar; aynı kararda birleşir mi?','1. hakem p₁',.94,'2. hakem p₂',.92,'İki hakem uzlaşır');

/* 54) Sayı Kuramı ve Bölünebilme Örüntüleri (e757-e766) */
unifPick('e757','🔢 3 ile Bölünebilme Sıklığı','1…N tam sayıları arasından K adet 3’ün katı vardır; rastgele seçilen sayı 3’e bölünür mü?','Üst sınır N',30,9,60,'3 katı adedi K',10,'Sayı 3’e bölünür');
bnTail('e758','2️⃣ Çift Sayı Rastgele Çekimi','N adet bağımsız rastgele sayı çekiminde her seferinde p olasılıkla çift sayı gelir; en az K çift olur mu?','Çekim N',14,4,30,'Çift olasılığı p',.5,'En az K çift',7,'En az {K} çift sayı');
hyDist('e759','💎 Asal Sayı Torbası Örneklemi','1…N sayılarının K tanesi asaldır; torbadan M sayı çekilince kaç tanesi asal çıkar?','Sayı N',30,10,50,'Asal sayısı K',10,'Çekilen M',6);
samePick('e760','➗ Aynı Kalan (Modüler Eşlik)','İki sayı mod N’de rastgele kalan verir; ikisinin kalanları eşit olur mu?','Mod N',7,2,15,'Aynı kalanı verirler');
diffPick('e761','🔀 Farklı Kalan (Modüler Fark)','İki bağımsız sayı mod N’de kalan bırakır; kalanları birbirinden farklı çıkar mı?','Mod N',6,2,15,'Kalanları farklıdır');
bnNone('e762','🔢 Sıfır Kalansız Çakışma Önleme','N rastgele indeks atamasının her birinde p olasılıkla mod çakışması olur; hiç çakışma olmaz mı?','Atama N',10,2,24,'Çakışma p',.05,'Hiç çakışma olmaz');
hyAny('e763','🔍 5’in Katı Bulma Şansı','N ardışık sayının K tanesi 5’in katıdır; M sayı çekilince en az biri 5’e bölünür mü?','Sayı N',30,10,60,'5 katı K',6,'Çekilen M',5,'En az biri 5’e bölünür');
bnAll('e764','➕ Tüm Çekilenlerin Tek Olması','N bağımsız seçimde her seferinde p olasılıkla tek sayı seçilir; hepsi tek sayı olur mu?','Seçim N',6,2,14,'Tek olasılığı p',.5,'Tüm sayılar tek olur');
geEq('e765','🔎 İlk Asal Sayı Denemesi','Her denemede asal sayı çekme olasılığı p; ilk asal sayı tam K. denemede mi gelir?','Asal oranı p',.35,'Deneme K',2,10,'İlk asal {K}. denemede');
equalBin('e766','⚖️ İki Grupta Eşit Çift Sayı','İki öğrenci N’er kez p olasılıklı çift sayı çeker; ikisi eşit sayıda çift sayı elde eder mi?','Çekim N',8,2,20,'Çift oranı p',.5,'Eşit sayıda çift çıkar');

/* 55) Özel Sayılar ve Basamak Özellikleri (e767-e776) */
hyDist('e767','🔺 Üçgensel Sayılar Örneklemi','Kutudaki N sayının K tanesi üçgensel sayıdır (1,3,6,10…); M sayı seçilince kaçı üçgensel olur?','Toplam N',30,10,50,'Üçgensel K',7,'Seçilen M',6);
unifPick('e768','🟦 Tam Kare Sayı Seçimi','N sayının K tanesi tam karedir; rastgele seçilen bir sayı tam kare çıkar mı?','Toplam N',36,9,60,'Tam kare K',6,'Tam kare seçilir');
bnTail('e769','🌀 Fibonacci Kartı Çekimi','Her çekimde p olasılıkla Fibonacci sayısı gelir; N çekimde en az K kez Fibonacci gelir mi?','Çekim N',15,4,30,'Fibonacci p',.25,'En az K kez',4,'En az {K} Fibonacci');
hyAny('e770','🔁 Palindrom Sayı Yakalama','N basamak grubunun K tanesi palindromdur; M kart seçilince en az bir palindrom gelir mi?','Kart N',30,10,55,'Palindrom K',5,'Çekilen M',6,'En az bir palindrom');
bnEq('e771','🔟 Son Basamağı Sıfır Olanlar','N rastgele seçimde her sefer p olasılıkla son basamak 0’dır; tam K tanesinin sonu 0 olur mu?','Seçim N',12,3,24,'Olasılık p',.1,'Tam K adet',2,'Tam {K} adet sonu 0');
samePick('e772','🔢 İki Basamaklı Son Rakam Eşleşmesi','İki sayı N olası son basamaktan birini rastgele alır; son basamakları aynı olur mu?','Basamak N',10,2,10,'Son basamakları aynı');
bnNone('e773','🚫 Tekrarlayan Rakamsız Kod','N hanenin her birinde p olasılıkla yasak sembol denk gelir; hiç yasak sembol olmaz mı?','Hane N',8,2,16,'Risk p',.1,'Hiç yasak sembol yok');
hyAll('e774','💠 Tüm Seçilenlerin Mükemmel/Özel Olması','N sayının K tanesi özel sayıdır; M sayı seçilince hepsi özel sayı çıkar mı?','Toplam N',25,6,45,'Özel K',10,'Seçilen M',3,'Hepsi özel sayı çıkar');
noAdj2('e775','🔗 Ardışık İki Özel Sayı Olmaması','N adımlı dizide her adımda p olasılıkla özel sayı gelir; art arda iki özel sayı gelmez mi?','Adım N',10,3,22,'Özel oranı p',.2,'Art arda iki özel yok');
allSlots('e776','🎨 K Farklı Mod Kalanının Tamamı','N sayı K farklı mod sınıfına rastgele düşer; her sınıfta en az bir sayı bulunur mu?','Sınıf K',4,'Sayı N',8,'Tüm sınıflar dolar');

/* 56) Düzlem Geometri ve Alan Oranları (e777-e786) */
innerSq('e777','🟩 Kare İçinde Küçük Kare Bölgesi','10×10 birim kare içine atılan rastgele nokta sol alt a×a’lık kareye düşer mi?','Küçük kenar a',4,'Nokta küçük kareye düşer');
marginSq('e778','🖼️ Çerçeve Dışı Güvenli Alan','1×1 birim kareye rastgele konan nokta kenarlardan en az d uzakta iç bölgede kalır mı?','Kenar payı d',.2,'İç bölgede kalır');
unifRatio('e779','📐 İki Dikdörtgen Alan Paylaşımı','Dikdörtgen pistin A alanı yeşil alan, B alanı yürüyüş yolu; rastgele seçilen nokta yeşil alana düşer mi?','Yeşil alan A',6,1,20,1,'Yol alanı B',4,1,20,1,'Yeşil alana düşer');
ringHit('e780','🎯 Hedef Halka Alan Oranı','Yarıçapı 10 olan diskte r₁ ve r₂ yarıçapları arasındaki halka bölgesine nokta düşer mi?','İç r₁',4,'Dış r₂',7,'Nokta halkaya düşer');
maxLe('e781','📏 N Noktanın Sınır İçinde Kalması','[0,1] aralığına atılan N rastgele noktanın en büyüğü X değerini aşmaz mı?','Nokta N',4,'Sınır X',.7,'Hepsi ≤ {X}');
minGe('e782','📐 N Noktanın Alt Sınırı Geçmesi','[0,1] aralığına atılan N rastgele noktanın en küçüğü X değerinin üzerinde kalır mı?','Nokta N',4,'Alt sınır X',.25,'Hepsi ≥ {X}');
med3Le('e783','⚖️ Üç Noktanın Ortancası (Medyan)','[0,1] aralığında rastgele 3 noktanın ortanca değeri X veya altında kalır mı?','Sınır X',.5,'Ortanca ≤ {X}');
bnTail('e784','🔺 Çokgen Köşegen Kesişimi','N rastgele deneyde p olasılıkla dışbükey koşul sağlanır; en az K deneyde sağlanır mı?','Deney N',12,4,25,'Koşul p',.75,'En az K deney',9,'En az {K} deneyde sağlanır');
distLe('e785','📏 İki Nokta Arası Uzaklık Sınırı','[0,1] doğru parçasına rastgele konan iki nokta arasındaki uzaklık d veya daha az mı?','Uzaklık d',.4,'|x−y| ≤ {d}');
noOverlap('e786','📐 İki Çubuğun Çakışmaması','[0,1] aralığına rastgele konan iki d uzunluklu pencerenin merkezleri birbirine çakışmaz mı?','Uzunluk d',.25,'İki aralık çakışmaz');

/* 57) Çember, Mesafe ve Koordinat Olasılığı (e787-e796) */
ringHit('e787','⭕ Diskte Orta Halka Bölgesi','Yarıçapı 10 cm olan dairede r₁..r₂ cm arasındaki boyalı halkaya düşme olasılığı nedir?','İç r₁',2,'Dış r₂',6,'Boyalı halkaya düşer');
meetWin('e788','⏱️ Çember Üzeri Yay Buluşması','Döngü T uzunluğunda iki nokta W yay mesafesi içinde konumlanır; yakınlaşırlar mı?','Döngü T',60,20,120,'Yay W',12,'Mesafe ≤ {W}');
distLe('e789','📍 Doğru Üzerinde Yakınlık','0 ile 1 arasında seçilen iki koordinat birbirine en çok d birim yakın mı?','Yakınlık d',.3,'Mesafe ≤ {d}');
noOverlap('e790','🛡️ Güvenli Mesafe Aralığı','0 ile 1 arasında seçilen iki sensör en az d mesafe ayrı yerleştirilmiş olur mu?','Mesafe d',.3,'Aralık ≥ {d}');
unifRatio('e791','🧭 Açısal Sektör Alanı','Dairede A derece taralı sektör, B derece boş sektör var; rastgele açı taralı alana düşer mi?','Taralı A (°)',90,15,240,15,'Boş B (°)',270,30,345,15,'Taralı sektöre düşer');
innerSq('e792','⬜ Koordinat Kutusu Bölgesi','10×10 koordinat düzleminde x < a ve y < a koşulu aynı anda sağlanır mı?','Sınır a',6,'Koordinat kutuya düşer');
marginSq('e793','🧱 Kenardan Uzak İç Nokta','Birim kare içinde rastgele (x, y) noktası tüm kenarlardan en az d içeride kalır mı?','Uzaklık d',.1,'İç bölgede kalır');
bnAll('e794','⭕ Çoklu Nokta Çember İçi Testi','N bağımsız atışın her biri p olasılıkla iç çembere düşer; tüm atışlar içerde mi?','Atış N',6,2,14,'İç çember p',.78,'Tüm atışlar içerde');
roundAdj('e795','🔄 Saat Kadranında Bitişik Konum','Saat benzeri N noktada iki işaretçi rastgele yerleştirilir; komşu konuma denk gelirler mi?','Nokta N',12,4,24,'İki işaretçi komşu');
nmTol('e796','📍 GPS Koordinat Konum Doğruluğu','Konum hatası eksende Normal(0, σ) metredir; hedef daire şeridi ±tol m içinde mi?','Sapma σ (m)',2,.5,8,.5,'Tolerans (m)',3.5,.5,12,.5,'|Hata| ≤ {T} m');

/* 58) Sıra İstatistikleri ve Uç Değerler (e797-e806) */
maxLe('e797','📊 N Bağımsız Ölçümün Maksimumu','[0,1] arası N rastgele ölçümün hepsi birden X sınırının altında kalır mı?','Ölçüm N',5,'Üst sınır X',.8,'Maksimum ≤ {X}');
minGe('e798','📉 N Bağımsız Ölçümün Minimumu','[0,1] arası N rastgele ölçümün en küçüğü bile X değerinin üstünde kalır mı?','Ölçüm N',4,'Alt sınır X',.2,'Minimum ≥ {X}');
med3Le('e799','⚖️ Üç Sensörün Medyan Filtresi','Üç gürültülü sensör okumasının ortancası (medyan) X eşiğinin altında kalır mı?','Eşik X',.6,'Medyan ≤ {X}');
nmGe('e800','📈 Yıllık En İyi Başarı Puanı','Performans dağılımı Normal(μ, σ) ise rastgele deneme H üst dilimini aşar mı?','Ortalama μ',70,40,95,2,'Sapma σ',10,2,25,1,'Hedef H',82,40,98,2,'Puan ≥ {H}');
nmLe('e801','⏱️ En Düşük Gecikme Hedefi','Sistem yanıt süresi Normal(μ, σ) ms’dir; eşik H ms altında yanıt gelir mi?','Ortalama μ (ms)',40,15,90,5,'Sapma σ (ms)',8,2,20,2,'Eşik H (ms)',35,10,90,5,'Yanıt ≤ {H} ms');
exLe('e802','⏳ İki İstekte İlk Bitiş Zamanı','Ortalama L süreli üstel süreç T süresinden önce tamamlanır mı?','Ortalama L',6,1,20,1,'Sınır T',8,1,25,1,'Süre ≤ {T}');
exGe('e803','🛡️ Uzun Ömür Eşiği','Ortalama L ömürlü bileşen T eşik süresinden uzun dayanır mı?','Ortalama L',10,2,30,1,'Eşik T',12,2,35,2,'Ömür ≥ {T}');
bnTail('e804','🏅 Üst Yüzdelik Öğrenci Sayısı','N öğrencinin her biri p olasılıkla %10’luk dilime girer; en az K öğrenci girer mi?','Öğrenci N',20,5,35,'Dilim p',.2,'En az K öğrenci',4,'En az {K} öğrenci girer');
hyDist('e805','📊 Seçilen Örnekte Üst Grup Payı','N öğrencinin K tanesi üst dilimde; M öğrenci seçilince kaçı üst dilimden çıkar?','Öğrenci N',30,10,50,'Üst grup K',8,'Seçilen M',6);
nmMean('e806','📐 Ortalama Değerin Merkeziliği','M gözlemin ortalaması gerçek değerden en çok tol birim sapar mı?','Gözlem M',9,1,25,'Sapma σ',3,.5,8,.5,'Tolerans',1.5,.2,5,.2,'|Ortalama hata| ≤ {T}');

/* 59) Ardışık Olaylar ve Seri Analizi (e807-e816) */
run3('e807','🔗 Üç Başarılı Deney Serisi','N denemede her başarı p olasılıklıdır; ardışık 3 başarı serisi oluşur mu?','Deneme N',10,3,16,'Başarı p',.6,'Art arda 3 başarı');
noAdj2('e808','🛡️ Ardışık İki Aksaklık Olmaması','N işlemde her aksaklık p olasılıklıdır; hiçbir zaman iki gün üst üste aksaklık olmaz mı?','İşlem N',12,3,24,'Aksaklık p',.2,'Art arda iki aksaklık yok');
geEq('e809','🎯 İlk Başarıya Kadar Deneme','Her denemede başarı olasılığı p; ilk başarı tam K. denemede gerçekleşir mi?','Başarı p',.4,'Deneme K',3,12,'İlk başarı {K}. denemede');
nbEq('e810','📈 R. Başarıya Tam K. Adımda Ulaşma','Her adımda başarı olasılığı p; R. başarı tam K. adımda mı tamamlanır?','Başarı p',.5,'Hedef başarı R',3,'Adım sayısı K',6,'{R}. başarı {K}. adımda');
bnEq('e811','🔢 N Atışta Tam K Başarı','N bağımsız denemenin her birinde p başarı olasılığı varken tam K başarı gelir mi?','Deneme N',10,2,20,'Başarı p',.5,'Tam K başarı',5,'Tam {K} başarı');
bnAll('e812','✨ Kesintisiz N Adım Serisi','N bağımsız adımın her biri p olasılıkla olumludur; seri hiç bozulmaz mı?','Adım N',6,2,14,'Olumlu p',.85,'Kesintisiz seri');
bnNone('e813','🌿 Sıfır Hata Serisi','N kontrolün her birinde p olasılıkla küçük hata çıkar; tüm seri sıfır hatayla tamamlanır mı?','Kontrol N',12,2,25,'Hata p',.05,'Sıfır hatayla tamamlanır');
kCheck3('e814','🔁 Üçlü Deneme İle Garanti','Her görev 3 bağımsız deneme hakkına sahiptir (her biri p); N görevin tamamı geçer mi?','Deneme p',.75,'Görev N',5,'Tüm görevler geçer');
equalBin('e815','⚖️ İki Eşit Uzunluklu Seride Eşitlik','İki bağımsız N denemelik dizide başarı olasılığı p; toplam başarı sayıları eşit çıkar mı?','Uzunluk N',6,2,18,'Başarı p',.5,'İki seri eşit sayıda');
run3('e816','🌦️ Üç Gün Art Arda Güneşli Hava','N günlük gözlemde her gün p olasılıkla güneşlidir; en az 3 gün üst üste güneş açar mı?','Gün N',10,3,16,'Güneş p',.65,'Art arda 3 güneşli gün');

/* 60) Kuyruk Sistemleri ve Hizmet Süreleri (e817-e826) */
exLe('e817','🏥 Gişe İşlem Tamamlanma Süresi','Hizmet süresi ortalama L dakikadır (üstel); işlem en çok T dakikada biter mi?','Ortalama L (dk)',4,1,15,1,'Sınır T (dk)',6,1,20,1,'En çok {T} dk sürer');
poTail('e818','👥 Dakikalık Müşteri Gelişi','Dakikada ortalama λ kişi danışmaya gelir (Poisson); bir dakikada en az K kişi gelir mi?','λ (kişi/dk)',3,.5,9,'En az K kişi',4,'En az {K} kişi');
poMax('e819','📞 Çağrı Merkezi Kuyruk Sınırı','Dakikada ortalama λ çağrı düşer (Poisson); operatör kapasitesi K altında kalır mı?','λ (çağrı/dk)',4,1,10,'Kapasite K',6,'En çok {K} çağrı');
par2('e820','🖥️ Çift Gişeden En Az Birinin Boşluğu','İki hizmet gişesinin boş bulunma olasılıkları P₁ ve P₂; gelen kişi beklemeden işlem yapar mı?','1. gişe boş p₁',.6,'2. gişe boş p₂',.65,'En az bir gişe boş');
bnTail('e821','⏱️ Randevu Dakikliği Oranı','N randevunun her biri p olasılıkla tam saatinde başlar; en az K randevu vaktinde mi?','Randevu N',16,4,30,'Dakiklik p',.88,'En az K randevu',14,'En az {K} randevu vaktinde');
nmLe('e822','📦 Kargo Teslim Süresi','Teslimat süresi Normal(μ, σ) saattir; söz verilen H saat içinde teslim edilir mi?','Ortalama μ (saat)',18,6,48,2,'Sapma σ',4,1,12,1,'Söz H (saat)',24,8,60,2,'Teslim ≤ {H} saat');
exGe('e823','🔌 Sunucu Kesintisiz Çalışma Süresi','Bakım aralıkları arası süre ortalama L gündür (üstel); en az T gün kesintisiz çalışır mı?','Ortalama L (gün)',20,5,60,5,'Hedef T (gün)',15,5,60,5,'En az {T} gün çalışır');
mix2('e824','🎫 Hızlı ve Standart Gişe Beklemesi','Başvuruların A oranı dijital ön onaylıdır (beklemesiz olasılığı P₁), diğerleri P₂; hızlı işlem olur mu?','Ön onaylı A',.65,'Ön onaylıda p₁',.92,'Diğerinde p₂',.45,'Hızlı işlem olur');
bnMax('e825','🛒 Kasa Kuyruğu Taşma Sınırı','N saat diliminin her birinde p olasılıkla yoğunluk oluşur; en çok K dilimde yoğunluk olur mu?','Dilim N',12,3,24,'Yoğunluk p',.15,'En çok K dilim',2,'En çok {K} yoğun dilim');
meetWin('e826','🤝 Kargo Alıcı Buluşma Penceresi','Teslimat ve alıcı T dakikalık aralıkta rastgele hazır olur, W dakika beklenir; elden teslim olur mu?','Aralık T (dk)',60,20,120,'Bekleme W (dk)',18,'Elden teslim gerçekleşir');

/* 61) Permütasyon, Eşleşme ve Dağıtım Mantığı (e827-e836) */
derange('e827','✉️ Mektup ve Zarf Eşleşmesi (Düzensizlik)','N isim ve N davetiye zarfı rastgele eşleşir; hiç kimseye kendi zarfı denk gelmez mi?','Zarf sayısı N',6,2,10,'Hiçbiri kendi zarfını almaz');
pair2('e828','🤝 Eşli Dağıtımda Aynı Grupta Olma','2N kişi rastgele N ikili gruba ayrılır; iki belirli kişi aynı ikilide yer alır mı?','Grup N',7,2,18,'Aynı ikilide olurlar');
orderAdj('e829','📚 Rafta İki Kitabın Yan Yana Durması','N farklı kitap rafa rastgele dizilir; iki belirli cilt yan yana gelir mi?','Kitap N',8,3,20,'İki cilt yan yana');
roundAdj('e830','🪑 Dairesel Masada Yan Yana Oturma','N kişi dairesel masaya rastgele oturur; iki akraba yan yana düşer mi?','Kişi N',8,4,20,'İki kişi yan yana');
allSlots('e831','📦 Tüm Kutuların Doldurulması','N nesne K özdeş kapasiteli kutuya rastgele dağıtılır; hiçbir kutu boş kalmaz mı?','Kutu K',4,'Nesne N',8,'Hiçbir kutu boş kalmaz');
emptyBox('e832','📥 İlk Kutunun Boş Kalma Şansı','M nesne N kutuya rastgele konduğunda 1 numaralı kutu tamamen boş kalır mı?','Kutu N',5,2,12,'Nesne M',7,'1. kutu boş kalır');
bday('e833','🎟️ Rastgele Kod Çakışması','N kullanıcı M olası numaradan rastgele seçer; en az iki kişiye aynı numara gelir mi?','Numara M',100,20,365,'Kullanıcı N',15,4,40,'En az iki kod çakışır');
samePick('e834','🔀 İki Kişinin Aynı Seçimi Yapması','İki katılımcı N seçenek arasından bağımsız olarak rastgele seçer; aynı seçeneği bulurlar mı?','Seçenek N',9,2,20,'Aynı seçeneği seçerler');
diffPick('e835','🎨 İki Kişinin Farklı Seçim Yapması','İki tasarımcı N renk paletinden rastgele seçer; ikisi farklı palet seçer mi?','Palet N',8,2,20,'Farklı palet seçerler');
unifPick('e836','🎲 Adil Çekilişle Alt Küme Payı','N numaralı karttan K tanesi yeşil; rastgele çekilen ilk kart yeşil olur mu?','Kart N',20,5,50,'Yeşil K',7,'Yeşil kart çekilir');

/* 62) Anket Metodolojisi ve Örneklem Hata Payı (e837-e846) */
pollErr('e837','🗳️ Örneklem Oranı Hata Payı','n kişilik ankette gerçek oran p iken tahmin edilen oran ±d hata payı içinde kalır mı?','Örneklem n',50,'Gerçek oran p',.5,'Hata payı d',.1,'Tahmin ±{d} içinde');
bnTail('e838','📋 Gönüllü Anket Yanıt Oranı','Gönderilen N anketin her biri p olasılıkla yanıtlanır; en az K yanıt toplanır mı?','Anket N',20,5,35,'Yanıt p',.6,'En az K yanıt',12,'En az {K} yanıt');
hyDist('e839','🏘️ Tabakalı Mahalle Örneklemesi','N hanenin K tanesi çok katlı apartman; M hane seçilince kaçı apartmandan çıkar?','Hane N',35,10,60,'Apartman K',20,'Seçilen M',6);
nmMean('e840','📊 Anket Ortalama Puan Güveni','M katılımcının ölçüm sapması Normal(0, σ)’dır; örneklem ortalaması ±tol içinde kalır mı?','Katılımcı M',16,4,30,'Sapma σ',2,.5,5,.5,'Tolerans',1,.2,3,.2,'|Ortalama hata| ≤ {T}');
agr2('e841','🔍 Çift Anketör Kodlama Uyumu','İki araştırmacı açık uçlu yanıtı P₁ ve P₂ olasılıkla doğru kodlar; aynı kodda buluşurlar mı?','1. araştırmacı p₁',.9,'2. araştırmacı p₂',.87,'İki kodlayıcı uyuşur');
hyAll('e842','✅ Kalite Denetiminde Temsil','N anket formunun K tanesi eksiksiz doldurulmuş; M form kontrol edilince hepsi tam çıkar mı?','Form N',25,8,45,'Tam K',20,'Kontrol M',4,'Hepsi eksiksiz çıkar');
bnNone('e843','🛡️ Anket Çift Kayıt Önleme','N formun her birinde p olasılıkla mükerrer giriş riski vardır; hiç mükerrer olmaz mı?','Form N',20,5,35,'Risk p',.02,'Sıfır mükerrer kayıt');
mix2('e844','📱 Karma Anket Yöntemi Katılımı','A oranı çevrimiçi yanıtlar (tamamlama P₁), kalanlar telefonla (P₂); rastgele katılımcı tamamlar mı?','Çevrimiçi A',.7,'Çevrimiçide p₁',.85,'Telefonda p₂',.6,'Anketi tamamlar');
unifRatio('e845','⚖️ Cinsiyet ve Yaş Kotası Dengesi','Grupta A kişi genç, B kişi yetişkin iken rastgele seçilen katılımcı genç gruptan mı olur?','Genç A',12,2,30,1,'Yetişkin B',18,2,40,1,'Genç katılımcı seçilir');
poEq('e846','📨 Açık Görüş Önerisi Akışı','Saatte ortalama λ vatandaş önerisi gelir (Poisson); bir saatte tam K öneri gelir mi?','λ (öneri/saat)',3,.5,8,'Tam K öneri',3,'Tam {K} öneri');

/* 63) Depo Yönetimi ve Adil Paketleme (e847-e856) */
bnTail('e847','📦 Gıda Kolisi Tam İçerik Kontrolü','N kolinin her biri p olasılıkla listedeki tüm ürünlere sahiptir; en az K koli tam mı?','Koli N',20,5,35,'Tamlık p',.92,'En az K tam',18,'En az {K} koli tam');
hyDist('e848','🥫 Depo Son Kullanma Tarihi Denetimi','N kutunun K tanesi yeni parti üretim; M kutu incelenince kaçı yeni parti çıkar?','Kutu N',30,10,50,'Yeni parti K',22,'İncelenen M',6);
nmTol('e849','⚖️ Paket Net Ağırlık Hassasiyeti','Dolum makinesi sapması Normal(0, σ) gramdır; tüketici yasası ±tol gram içinde mi?','Sapma σ (g)',4,1,12,1,'Tolerans (g)',8,2,20,1,'|Sapma| ≤ {T} g');
bnNone('e850','🛡️ Kırılabilir Ürün Köpük Koruması','N paketin her birinde p olasılıkla taşıma hasarı oluşur; tüm paketler hasarsız varır mı?','Paket N',15,3,30,'Hasar p',.02,'Tüm paketler hasarsız');
exLe('e851','🚚 Depo Yükleme Süresi','Bir paletin araca yüklenmesi ortalama L dakikadır (üstel); en çok T dakikada biter mi?','Ortalama L (dk)',5,1,15,1,'Sınır T (dk)',8,1,20,1,'En çok {T} dk sürer');
poMax('e852','📋 Sipariş Hazırlama İade Talebi','Günde ortalama λ adres değişikliği gelir (Poisson); günde en çok K değişiklik olur mu?','λ (talep/gün)',2,.5,7,'Sınır K',3,'En çok {K} talep');
par2('e853','🏷️ Çift Barkod Okuyucu Doğrulama','Lazer P₁ ve kamera P₂ okuyucularından en az biri paket etiketini ilk geçişte okur mu?','Lazer p₁',.96,'Kamera p₂',.94,'Etiket okunur');
emptyBox('e854','📥 Raf Gözlerinin Boş Kalması','M yeni ürün N raf gözüne rastgele atanırsa 1. raf gözü tamamen boş kalır mı?','Raf gözü N',6,2,12,'Ürün M',8,'1. göz boş kalır');
bnAll('e855','❄️ Soğuk Depo Kapı Contası','N soğuk odanın her biri p olasılıkla sızdırmazlık testini geçer; tüm odalar sızdırmaz mı?','Oda N',8,2,16,'Geçme p',.95,'Tüm odalar sızdırmaz');
hyAny('e856','🔍 Karışık Parti Ayıklama','N paketten K tanesinin etiketi hatalı yapışmış; M paket seçilince en az biri yakalanır mı?','Paket N',36,10,60,'Hatalı K',4,'Seçilen M',6,'En az biri yakalanır');

/* 64) Yazılım Testi ve Dağıtık Sistemler (e857-e866) */
bnTail('e857','🧪 Otomatik Birim Test Paketi','N servisin her biri p olasılıkla tüm birim testlerini geçer; en az K servis geçer mi?','Servis N',18,4,32,'Geçme p',.9,'En az K servis',16,'En az {K} servis geçer');
kCheck3('e858','🔄 Üçlü Kopya (Quorum) Yazılım Doğruluğu','Her sunucu düğümü komutu p olasılıkla hatasız işler (3 kopya); N işlem sağlam mı?','Düğüm p',.92,'İşlem N',6,'Tüm işlemler sağlam');
par2('e859','🌐 Aktif-Aktif Yük Dengeleyici','Birincil P₁ ve ikincil P₂ sunuculardan en az biri gelen isteğe ayakta yanıt verir mi?','1. sunucu p₁',.97,'2. sunucu p₂',.96,'Hizmet kesintisiz sürer');
exLe('e860','⚡ Önbellek Yenileme Süresi','Mikroservis önbelleğinin ısınma süresi ortalama L sn’dir (üstel); en çok T sn’de hazır olur mu?','Ortalama L (sn)',4,1,15,1,'Sınır T (sn)',6,1,20,1,'En çok {T} sn sürer');
nmLe('e861','⏱️ API Yanıt Gecikmesi (SLA)','Uç nokta yanıt süresi Normal(μ, σ) ms’dir; SLA sınırı H ms içinde kalır mı?','Ortalama μ (ms)',85,30,180,5,'Sapma σ (ms)',15,5,40,5,'SLA H (ms)',110,40,220,5,'Yanıt ≤ {H} ms');
bnNone('e862','🛡️ Bellek Sızıntısı Olmayan Sürüm','N derleme modülünün her birinde p olasılıkla regresyon çıkar; tüm sürüm temiz çıkar mı?','Modül N',15,3,30,'Regresyon p',.02,'Sürüm tamamen temiz');
hyAny('e863','🔍 Bulanık Testte (Fuzzing) Hata Bulma','N girdi örüntüsünden K tanesi uç durum tetikler; M girdi denenince en az biri bulunur mu?','Örüntü N',40,10,70,'Uç durum K',4,'Denenen M',8,'En az bir uç durum bulunur');
poMax('e864','📊 Dakikalık Yeniden Deneme (Retry)','Dakikada ortalama λ geçici ağ hatası alınır (Poisson); en çok K yeniden deneme olur mu?','λ (hata/dk)',2,.5,7,'Sınır K',3,'En çok {K} deneme');
allSlots('e865','🔀 Yükün Tüm İşçilere Dağılması','N istek K işlemci çekirdeğine rastgele dağıtılır; tüm çekirdekler en az bir iş alır mı?','Çekirdek K',4,'İstek N',9,'Tüm çekirdekler çalışır');
bday('e866','🔑 Rastgele İstek Kimliği Çarpışması','N oturum M olası kısa önek içinden atanırsa en az iki oturumun öneki çakışır mı?','Önek M',120,30,365,'Oturum N',16,4,40,'En az iki önek çakışır');

/* 65) Yeşil Mimari ve Sürdürülebilir Yapı (e867-e876) */
bnTail('e867','🪟 Üçlü Cam Isı Yalıtım Uyumu','N pencerenin her biri p olasılıkla sızdırmazlık testini geçer; en az K pencere geçer mi?','Pencere N',20,5,36,'Geçme p',.9,'En az K pencere',18,'En az {K} pencere geçer');
unifRatio('e868','☀️ Güney Cephe Gün Işığı Payı','Bina cephesinde A birim gün ışığı penceresi, B birim dolu duvar var; seçilen nokta cam mı?','Cam A (m²)',18,2,40,2,'Duvar B (m²)',24,2,50,2,'Pencereye denk gelir');
nmLe('e869','🌿 Yeşil Bina Enerji Tüketimi','Yıllık bina enerji ihtiyacı Normal(μ, σ) kWh/m²’dir; pasif ev sınırı H altında kalır mı?','Ortalama μ',22,10,45,1,'Sapma σ',3,1,10,.5,'Pasif sınır H',25,10,50,1,'Tüketim ≤ {H}');
hyDist('e870','🧱 Geri Kazanılmış Tuğla Seçimi','N palet tuğlanın K tanesi eski yapıdan geri kazanılmış; M palet alınınca kaçı geri kazanımlı olur?','Palet N',28,8,50,'Kazanımlı K',12,'Alınan M',6);
bnAll('e871','💧 Yağmur Suyu Toplama Olukları','N çatı oluğunun her biri p olasılıkla filtreli toplanır; tüm oluklar sarnıca temiz akar mı?','Oluk N',8,2,16,'Temiz p',.94,'Tüm oluklar temiz');
par2('e872','🌬️ Doğal Havalandırma Menfezleri','Kuzey P₁ ve güney P₂ otomatik menfezlerinin açılma olasılığı; binada hava akışı sağlanır mı?','Kuzey p₁',.92,'Güney p₂',.9,'En az biri açılır');
nmTol('e873','🔇 Akustik Duvar Ses Yalıtımı','Duvar yalıtım sapması Normal(0, σ) dB’dir; konut konfor aralığı ±tol dB içinde mi?','Sapma σ (dB)',1.5,.5,5,.5,'Tolerans (dB)',2.5,.5,8,.5,'|Sapma| ≤ {T} dB');
bnNone('e874','🚿 Akıllı Musluk Sızıntı Önleme','N su armatürünün her birinde p olasılıkla damlama oluşur; tüm bina damlamasız kalır mı?','Armatür N',16,4,32,'Damlama p',.02,'Hiç damlama olmaz');
poTail('e875','🚲 Yeşil Bina Bisiklet Parkı Kullanımı','Sabah saatte ortalama λ çalışan bisikletle gelir (Poisson); en az K bisiklet park edilir mi?','λ (kişi/saat)',5,1,12,'En az K bisiklet',6,'En az {K} bisiklet');
exGe('e876','🔋 Çatı Isı Pompası Verim Süresi','Isı pompasının kesintisiz yüksek COP çalışma süresi ortalama L saattir (üstel); en az T saat sürer mi?','Ortalama L (saat)',14,3,30,1,'Hedef T (saat)',12,2,35,2,'En az {T} saat sürer');

/* 66) Navigasyon, Haritalama ve Rotalama (e877-e886) */
par2('e877','🛰️ Çift Uydu Takımyıldızı Kilidi','GPS P₁ ve Galileo P₂ sinyallerinden en az biri kentsel kanyonda konum sağlar mı?','GPS p₁',.9,'Galileo p₂',.88,'En az biri konum verir');
bnTail('e878','🗺️ Açık Sokak Haritası Güncelliği','N mahalle kavşağının her biri p olasılıkla güncel haritada doğrudur; en az K kavşak doğru mu?','Kavşak N',20,5,35,'Doğruluk p',.9,'En az K kavşak',18,'En az {K} kavşak doğru');
nmTol('e879','🧭 Dijital Pusula Yön Sapması','Manyetometre sapması Normal(0, σ) derecedir; yürüyüş pusulası ±tol derece içinde mi?','Sapma σ (°)',2,.5,8,.5,'Tolerans (°)',4,1,12,1,'|Sapma| ≤ {T}°');
exLe('e880','⏱️ Yeniden Rota Hesaplama Süresi','Sapma sonrası yeni güvenli rota hesaplama süresi ortalama L sn’dir (üstel); en çok T sn sürer mi?','Ortalama L (sn)',1.5,.5,5,.5,'Sınır T (sn)',2.5,.5,8,.5,'En çok {T} sn sürer');
hyAny('e881','🚧 Kapalı Yol İşareti Saptama','N harita bağlantısının K tanesinde geçici çalışma var; M rota kontrolünde en az biri saptanır mı?','Bağlantı N',35,10,60,'Çalışma K',5,'Kontrol M',6,'En az biri saptanır');
ser2('e882','🚗 Çevrimdışı Harita ve Pil Tasarrufu','Yerel harita önbelleği P₁ ve düşük güç modu P₂ bağımsız çalışır; uzun gezi güvenle biter mi?','Harita p₁',.96,'Pil p₂',.94,'İkisi de destekler');
bnNone('e883','📍 Yanlış Tek Yön Etiketi Riski','N yeni sokağın her birinde p olasılıkla yön hatası bulunur; tüm bölge hatasız çıkar mı?','Sokak N',14,3,30,'Hata p',.02,'Tüm sokaklar hatasız');
distLe('e884','📏 İki Sürücünün Kavşak Yakınlığı','1 km’lik bulvarda rastgele konumdaki iki paylaşım aracı birbirine d km’den yakın mı?','Yakınlık d (km)',.3,'Mesafe ≤ {d} km');
poMax('e885','🚦 Dakikalık Rota Güncelleme İsteği','Dakikada ortalama λ trafik güncellemesi gelir (Poisson); en çok K güncelleme işlenir mi?','λ (istek/dk)',3,.5,8,'Sınır K',4,'En çok {K} istek');
unifPick('e886','🌳 En Kısa ve Yeşil Rota Payı','N geçerli alternatif rotadan K tanesi ağaçlıklı gölge rota; rastgele öneri gölgeli çıkar mı?','Rota N',12,4,25,'Gölgeli K',5,'Gölgeli rota önerilir');

/* 67) Günlük Zaman Yönetimi ve Planlama (e887-e896) */
bnWeek('e887','📅 Haftalık Erken Kalkma Hedefi','Haftanın her günü p olasılıkla planlanan saatte uyanılır; en az K gün hedef tutar mı?','Günlük uyum p',.75,'En az K gün',5,'En az {K} gün tutar');
meetWin('e888','☕ Öğle Yemeği Arkadaş Buluşması','İki çalışma arkadaşı T dakikalık öğle arasında rastgele gelir ve W dk bekler; buluşurlar mı?','Ara T (dk)',60,20,120,'Bekleme W (dk)',15,'Öğle arası buluşurlar');
noOverlap('e889','🗓️ Çakışmayan Toplantı Odaları','İki küçük ekip 1 saatlik aralıkta rastgele saat seçip d saat oda kullanır; çakışmazlar mı?','Süre d (saat)',.25,'Odalar çakışmaz');
exLe('e890','✅ Günlük Odaklı Görev Tamamlama','Bir çalışma bloğunun bitirilme süresi ortalama L dakikadır (üstel); en çok T dakikada biter mi?','Ortalama L (dk)',25,10,60,5,'Hedef T (dk)',35,10,90,5,'En çok {T} dk sürer');
nmLe('e891','🚌 Sabah Hazırlık ve Yola Çıkış','Evden çıkış saati hedefe göre Normal(μ, σ) dk farktadır; en geç H dk içinde çıkılır mı?','Ortalama μ (dk)',20,5,45,5,'Sapma σ (dk)',5,1,15,1,'Sınır H (dk)',25,5,55,5,'Hazırlık ≤ {H} dk');
bnAll('e892','📵 Akşam Ekran Dinlenme Molası','N akşamın her biri p olasılıkla yatmadan 1 saat önce ekransız geçer; tüm hafta ekransız mı?','Akşam N',7,2,14,'Ekransız p',.82,'Tüm akşamlar ekransız');
hyDist('e893','📝 Haftalık Yapılacaklar Listesi','N görevin K tanesi yüksek öncelikli; rastgele M görev seçilince kaçı yüksek öncelikli çıkar?','Görev N',20,6,40,'Öncelikli K',8,'Seçilen M',5);
poTail('e894','💡 Odaklanma Molası Esneme Sayısı','Günde ortalama λ kısa esneme molası verilir (Poisson); bir günde en az K mola verilir mi?','λ (mola/gün)',4,.5,9,'En az K mola',5,'En az {K} mola');
bnNone('e895','⏰ Çalar Saat Erteleme Sınırı','N iş gününün her birinde p olasılıkla alarm ertelenir; tüm günlerde tek seferde kalkılır mı?','Gün N',10,2,20,'Erteleme p',.08,'Hiç ertelenmez');
unifRatio('e896','⏳ Derin Çalışma Zaman Payı','Günün çalışma saatlerinde A saat derin odak, B saat toplantı var; rastgele an derin odak mı?','Odak A (saat)',4,1,8,1,'Toplantı B (saat)',4,1,8,1,'Derin odak zamanı');

/* 68) Mevsimsel Döngüler ve Ekosistem Dengesi (e897-e906) */
bnTail('e897','🌸 İlkbahar Çiçeklenme Takvimi','N meyve ağacının her biri p olasılıkla don sonrası çiçek açar; en az K ağaç çiçeklenir mi?','Ağaç N',20,5,36,'Çiçeklenme p',.85,'En az K ağaç',17,'En az {K} ağaç çiçeklenir');
nmGe('e898','🌧️ Kış Kar Örtüsü Kalınlığı','Dağ eteği kar kalınlığı Normal(μ, σ) cm’dir; bahar su rezervi eşiği H aşılır mı?','Ortalama μ (cm)',85,30,180,5,'Sapma σ (cm)',18,5,45,5,'Eşik H (cm)',75,25,180,5,'Kalınlık ≥ {H} cm');
hyDist('e899','🐦 Göçmen Kuş Halkalama Analizi','Ağla yakalanan N kuşun K tanesi geçen yıldan halkalı; M kuş incelenince kaçı halkalı çıkar?','Kuş N',30,10,50,'Halkalı K',11,'İncelenen M',6);
exGe('e900','🍂 Yaprak Dökümü Örtüsü Süresi','Orman tabanı nemli yaprak örtüsü ortalama L hafta kalır (üstel); en az T hafta toprağı korur mu?','Ortalama L (hf)',12,3,30,1,'Hedef T (hf)',10,2,30,2,'En az {T} hafta korur');
poMax('e901','⛈️ Yaz Fırtınası Sayısı','Ayda ortalama λ kısa sağanak görülür (Poisson); bir ayda en çok K sağanak olur mu?','λ (sağanak/ay)',3,.5,8,'Sınır K',4,'En çok {K} sağanak');
bnAll('e902','🦔 Kış Uykusu Hayvan Barınağı','N doğal kovuğun her biri p olasılıkla su baskınından korunaklıdır; tüm barınaklar kuru mu?','Kovuk N',10,2,20,'Korunaklı p',.93,'Tüm barınaklar kuru');
mix2('e903','🌱 Mevsimsel Tohum Çimlenmesi','Tohumların A oranı yerli türdür (çimlenme P₁), diğerleri P₂; seçilen tohum baharda filizlenir mi?','Yerli oran A',.7,'Yerlide p₁',.85,'Diğerinde p₂',.55,'Tohum filizlenir');
bnNone('e904','🌾 Erken Sonbahar Kırağı Riski','N vadinin her birinde p olasılıkla erken kırağı düşer; tüm vadiler kırağısız kalır mı?','Vadi N',12,3,24,'Kırağı p',.05,'Tüm vadiler korunur');
nmTol('e905','🌡️ Göç Mevsimi Sıcaklık Kayması','Bahar ortalama sıcaklık farkı Normal(0, σ) °C’dir; ekolojik uyum ±tol °C içinde mi?','Sapma σ (°C)',1.2,.2,4,.2,'Tolerans (°C)',2,.5,6,.5,'|Sapma| ≤ {T} °C');
unifRatio('e906','☀️ Gün Işığı Süresi Oranı','Mevsim gününde A saat gündüz, B saat gece vardır; rastgele seçilen an gündüze denk gelir mi?','Gündüz A (saat)',13,6,18,1,'Gece B (saat)',11,6,18,1,'An gündüze düşer');

/* 69) Akademik Dürüstlük ve Sınav Ölçümü (e907-e916) */
bnTail('e907','📝 Soru Bankası Kalite Onayı','N özgün sorunun her biri p olasılıkla bilimsel doğrulamadan geçer; en az K soru onaylanır mı?','Soru N',20,5,35,'Onay p',.9,'En az K soru',18,'En az {K} soru onaylı');
agr2('e908','👩‍🏫 Çift Değerlendirici Puan Uyumu','İki bağımsız öğretmen açık uçlu cevabı P₁ ve P₂ olasılıkla tutarlı puanlar; uyuşurlar mı?','1. öğretmen p₁',.91,'2. öğretmen p₂',.89,'İki öğretmen uyuşur');
hyDist('e909','📚 Sınav Kitapçığı Konu Dengesi','N soruluk havuzun K tanesi yorumlama becerisi sorusu; M soru seçilince kaçı yorumlama olur?','Havuz N',30,10,50,'Yorum K',14,'Seçilen M',6);
nmTol('e910','📊 Değerlendirme Rubriği Tutarlılığı','Puanlama farkı Normal(0, σ) puandır; adil değerlendirme ±tol puan içinde kalır mı?','Sapma σ',2.5,.5,8,.5,'Tolerans',4,1,15,1,'|Fark| ≤ {T} puan');
bnNone('e911','🔍 Kaynakça Atıf Doğruluğu','N akademik ödevin her birinde p olasılıkla eksik kaynakça vardır; tüm sınıf eksiksiz mi?','Ödev N',18,4,35,'Eksik p',.03,'Tüm ödevler eksiksiz');
bnAll('e912','🛡️ Sınav Kitapçığı Baskı Doğruluğu','N baskı formunun her biri p olasılıkla net ve hatasız çıkar; tüm kitapçıklar hatasız mı?','Form N',10,2,20,'Hatasız p',.96,'Tüm formlar hatasız');
exLe('e913','⏱️ Çevrimiçi Ödev Yükleme Süresi','Öğrenci proje dosyasının sisteme yüklenmesi ortalama L sn’dir (üstel); en çok T sn sürer mi?','Ortalama L (sn)',5,1,15,1,'Sınır T (sn)',8,1,20,1,'En çok {T} sn sürer');
derange('e914','✍️ Anonim Ödev Kodlama Eşlemesi','N öğrenci ödevleri isim gizlenip rastgele kodlanır; hiçbir kâğıt kendi sırasındaki koda düşmez mi?','Ödev N',6,2,10,'Tüm kodlar yer değiştirir');
pollErr('e915','📋 Ders Memnuniyet Anketi Hassasiyeti','n öğrencilik geri bildirimde oran p iken ölçüm ±d hata payı içinde yansıtılır mı?','Öğrenci n',45,'Gerçek oran p',.75,'Hata payı d',.1,'Ölçüm ±{d} içinde');
unifPick('e916','🎯 Adil Proje Konusu Çekilişi','N araştırma konusundan K tanesi uygulamalı saha projesi; ilk kurada saha projesi gelir mi?','Konu N',24,6,50,'Saha K',8,'Saha projesi seçilir');

/* 70) Bilimsel Merak ve Mantık Sentezi (e917-e926) */
bnTail('e917','🌟 Günlük Bilim Merakı Soruları','N hafta boyunca her hafta p olasılıkla yeni bir deney gözlemi yapılır; en az K hafta yapılır mı?','Hafta N',20,5,36,'Gözlem p',.8,'En az K hafta',16,'En az {K} hafta gözlem');
kCheck3('e918','🔬 Üçlü Doğrulama Hipotez Testi','Üç bağımsız yöntemle her kontrol p olasılıkla doğru bulguyu yakalar; N test sağlam mı?','Yöntem p',.85,'Test N',5,'Tüm hipotez testleri sağlam');
hyAll('e919','🧪 Kontrol ve Deney Grubu Seçimi','N örneğin K tanesi etiketli temiz referans; M örnek çekilince hepsi referans çıkar mı?','Örnek N',24,8,45,'Referans K',18,'Çekilen M',4,'Hepsi referans çıkar');
nmMean('e920','📏 Büyük Sayılar Yasası Yakınsaması','M bağımsız ölçümün sapması Normal(0, σ) iken ortalamanın |hatası| ≤ tol sınırında kalır mı?','Ölçüm M',12,2,30,'Sapma σ',3,.5,8,.5,'Tolerans',1.2,.2,4,.2,'|Ortalama hata| ≤ {T}');
poTail('e921','💡 Bilim Kulübü Yeni Soru Üretimi','Toplantıda saatte ortalama λ özgün merak sorusu sorulur (Poisson); en az K soru gelir mi?','λ (soru/saat)',4,.5,10,'En az K soru',5,'En az {K} soru');
exGe('e922','🧭 Kalıcı Merak ve Okuma Süresi','Bir bilimsel makaleye odaklanma süresi ortalama L dakikadır (üstel); en az T dakika sürer mi?','Ortalama L (dk)',12,3,30,1,'Hedef T (dk)',10,2,30,2,'En az {T} dk sürer');
par2('e923','🔭 Çift Gözlem Tekniği Başarısı','Simülasyon P₁ ve teorik formül P₂ yöntemlerinden en az biri sonuca tam uyum sağlar mı?','Simülasyon p₁',.95,'Formül p₂',.96,'En az biri uyum sağlar');
ser2('e924','⚖️ Hipotez ve Etik Onay Uyumu','Bilimsel tutarlılık P₁ ve etik ilke uygunluğu P₂ bağımsızdır; proje iki ölçütü de karşılar mı?','Bilimsel p₁',.96,'Etik p₂',.98,'İki ölçüt de sağlanır');
bnAll('e925','🌍 Sürdürülebilir Gelecek İlkeleri','N topluluk projesinin her biri p olasılıkla sıfır atık ve adil erişim sağlar; tümü uygular mı?','Proje N',8,2,16,'Uyum p',.92,'Tüm projeler uygular');
agr2('e926','🎓 Teori ve Monte Carlo Benzetimi Uyumu','İki bağımsız doğrulama yaklaşımı P₁ ve P₂ olasılıkla doğru sonucu onaylar; ortak karara varır mı?','Teori p₁',.97,'Benzetim p₂',.96,'İki yöntem uzlaşır');

CAT.push(
  ['☀️ Güneş Enerjisi ve Fotovoltaik','Çatı panelleri, ışınım ve inverter verimi',['e227','e228','e229','e230','e231','e232','e233','e234','e235','e236']],
  ['🌬️ Rüzgâr ve Hidroelektrik Enerji','Türbin dizileri, akış debisi ve temiz enerji',['e237','e238','e239','e240','e241','e242','e243','e244','e245','e246']],
  ['🔋 Akıllı Şebeke ve Enerji Depolama','Batarya modülleri, şarj dengesi ve koruma',['e247','e248','e249','e250','e251','e252','e253','e254','e255','e256']],
  ['🪸 Deniz, Okyanus ve Resif Ekolojisi','Mercan tutunması, tuzluluk ve deniz canlıları',['e257','e258','e259','e260','e261','e262','e263','e264','e265','e266']],
  ['🌲 Orman Ekosistemi ve Biyoçeşitlilik','Fidan sağkalımı, kanopi örtüsü ve yaban koridoru',['e267','e268','e269','e270','e271','e272','e273','e274','e275','e276']],
  ['♻️ Sıfır Atık ve Döngüsel Ekonomi','Cam dönüşümü, kompost ve onarım ekonomisi',['e277','e278','e279','e280','e281','e282','e283','e284','e285','e286']],
  ['💧 Temiz Su ve Hidroloji','Su arıtma, kaynak kalitesi ve yağmur hasadı',['e287','e288','e289','e290','e291','e292','e293','e294','e295','e296']],
  ['🌦️ İklim Gözlemi ve Meteoroloji','Hava istasyonları, yağış ve sıcaklık analizi',['e297','e298','e299','e300','e301','e302','e303','e304','e305','e306']],
  ['🌾 Sürdürülebilir Tarım ve Gıda Güvenliği','Damla sulama, tohum verimi ve doğal koruma',['e307','e308','e309','e310','e311','e312','e313','e314','e315','e316']],
  ['🐝 Tozlaşma ve Toprak Sağlığı','Arı ekosistemi, pH dengesi ve mikroflora',['e317','e318','e319','e320','e321','e322','e323','e324','e325','e326']],
  ['🦌 Yaban Hayatı Koruma ve Barınaklar','Kuş halkalama, ekolojik geçit ve izleme',['e327','e328','e329','e330','e331','e332','e333','e334','e335','e336']],
  ['🚨 Afet Hazırlığı ve Erken Uyarı','Erken alarm, tahliye tatbikatı ve acil kit',['e337','e338','e339','e340','e341','e342','e343','e344','e345','e346']],
  ['🩺 Koruyucu Sağlık ve Tanı Güvenilirliği','Tarama testleri, hijyen ve erken teşhis',['e347','e348','e349','e350','e351','e352','e353','e354','e355','e356']],
  ['🚑 Acil Müdahale ve İlkyardım Lojistiği','Ambulans varışı, AED erişimi ve ilkyardım',['e357','e358','e359','e360','e361','e362','e363','e364','e365','e366']],
  ['🧬 Genetik, Biyoinformatik ve Hücre Biyolojisi','Kalıtım, dizileme doğruluğu ve hücre dengesi',['e367','e368','e369','e370','e371','e372','e373','e374','e375','e376']],
  ['🥗 Beslenme Bilimi ve Günlük Sağlık','Dengeli öğün, su tüketimi ve uyku hijyeni',['e377','e378','e379','e380','e381','e382','e383','e384','e385','e386']],
  ['❄️ Aşı Lojistiği ve Soğuk Zincir','Soğutucu stabilitesi, taşıma ve stok takibi',['e387','e388','e389','e390','e391','e392','e393','e394','e395','e396']],
  ['🫀 Biyomedikal Sensörler ve Cihaz Güvenliği','Nabız ölçer, kalibrasyon ve hastane güvenliği',['e397','e398','e399','e400','e401','e402','e403','e404','e405','e406']],
  ['🔐 Şifreleme ve Parola Dayanıklılığı','Kriptografi, anahtar rastgeleliği ve iki aşama',['e407','e408','e409','e410','e411','e412','e413','e414','e415','e416']],
  ['🛡️ Siber Hijyen ve Oltalama Kalkanı','Güvenli e-posta, güncelleme ve zararlı tespiti',['e417','e418','e419','e420','e421','e422','e423','e424','e425','e426']],
  ['☁️ Bulut Yedekleme ve Veri Bütünlüğü','Sağlama toplamı, çoğullama ve kurtarma hızı',['e427','e428','e429','e430','e431','e432','e433','e434','e435','e436']],
  ['📡 Ağ İletişimi ve Hata Düzeltme','Paket iletimi, gecikme ve parite kontrolü',['e437','e438','e439','e440','e441','e442','e443','e444','e445','e446']],
  ['🔒 Dijital Gizlilik ve Erişim Kontrolü','En az yetki, anonimleştirme ve izin güvenliği',['e447','e448','e449','e450','e451','e452','e453','e454','e455','e456']],
  ['🤖 Yapay Zekâ Etiği ve Adil Veri Setleri','Etiketleme uyumu, yanlılık denetimi ve şeffaflık',['e457','e458','e459','e460','e461','e462','e463','e464','e465','e466']],
  ['📊 Makine Öğrenmesi Doğrulama ve Güven','Çapraz doğrulama, kalibrasyon ve kararlılık',['e467','e468','e469','e470','e471','e472','e473','e474','e475','e476']],
  ['🦾 Robotik ve Otonom Sensör Güvenliği','Lidar füzyonu, engel algılama ve acil duruş',['e477','e478','e479','e480','e481','e482','e483','e484','e485','e486']],
  ['🗳️ Sivil Katılım ve Adil Temsil','Kura adaleti, mahalle meclisi ve eşit temsil',['e487','e488','e489','e490','e491','e492','e493','e494','e495','e496']],
  ['♿ Erişilebilirlik ve Kapsayıcı Tasarım','Rampalar, sesli anons, altyazı ve ekran okuyucu',['e497','e498','e499','e500','e501','e502','e503','e504','e505','e506']],
  ['🤝 Mahalle Dayanışması ve Gönüllülük','Toplum bahçesi, kitap paylaşımı ve gönüllü ağı',['e507','e508','e509','e510','e511','e512','e513','e514','e515','e516']],
  ['📰 Medya Okuryazarlığı ve Bilgi Doğrulama','Kaynak teyidi, çift editör ve bilimsel atıf',['e517','e518','e519','e520','e521','e522','e523','e524','e525','e526']],
  ['🏛️ Açık Veri, Şeffaflık ve Etik Denetim','Bağımsız denetim, açık ihale ve bütçe uyumu',['e527','e528','e529','e530','e531','e532','e533','e534','e535','e536']],
  ['🚌 Toplu Taşıma ve Yeşil Şehir Hareketliliği','Elektrikli otobüs, tramvay ve metro dakikliği',['e537','e538','e539','e540','e541','e542','e543','e544','e545','e546']],
  ['🚲 Bisiklet, Yaya Güvenliği ve Akıllı Kavşak','Yeşil dalga, yaya geçidi ve bisiklet paylaşımı',['e547','e548','e549','e550','e551','e552','e553','e554','e555','e556']],
  ['🚆 Demiryolu ve Temiz Lojistik','Hızlı tren, makas güvenliği ve rejeneratif fren',['e557','e558','e559','e560','e561','e562','e563','e564','e565','e566']],
  ['✈️ Havacılık Emniyeti ve Hava Trafiği','Üçlü uçuş bilgisayarı, ILS ve pist güvenliği',['e567','e568','e569','e570','e571','e572','e573','e574','e575','e576']],
  ['🛰️ Uzay Görevleri ve Uydu Telemetrisi','Küp uydu paketleri, yıldız izleyici ve yörünge',['e577','e578','e579','e580','e581','e582','e583','e584','e585','e586']],
  ['🔭 Gözlemsel Astronomi ve Teleskop Planlama','Açık gök gecesi, meteor sayımı ve ötegezegen',['e587','e588','e589','e590','e591','e592','e593','e594','e595','e596']],
  ['⚛️ Modern Fizik, Fotonlar ve Çekirdek','Foton sayacı, çift yarık ve kozmik müonlar',['e597','e598','e599','e600','e601','e602','e603','e604','e605','e606']],
  ['⚗️ Analitik Kimya ve Çözelti Laboratuvarı','Titrasyon, pH kalibrasyonu ve saflık testi',['e607','e608','e609','e610','e611','e612','e613','e614','e615','e616']],
  ['💎 Malzeme Bilimi ve Kristal Yapılar','Yarı iletken verimi, çelik çekme ve ince film',['e617','e618','e619','e620','e621','e622','e623','e624','e625','e626']],
  ['🌍 Jeoloji, Deprem Mühendisliği ve Maden Bilimi','Sismik izolatör, zemin gücü ve erken uyarı',['e627','e628','e629','e630','e631','e632','e633','e634','e635','e636']],
  ['⚙️ Mekanik Güvenilirlik ve Endüstriyel Kalite','Tork kontrolü, CNC hassasiyeti ve acil stop',['e637','e638','e639','e640','e641','e642','e643','e644','e645','e646']],
  ['📏 Metroloji, Kalibrasyon ve Hassas Ölçüm','Lazer ölçüm, kütle standardı ve kumpas ayarı',['e647','e648','e649','e650','e651','e652','e653','e654','e655','e656']],
  ['📚 Okul, Öğrenme ve Kütüphane Bilimi','Okuma alışkanlığı, kitap değişimi ve etüt',['e657','e658','e659','e660','e661','e662','e663','e664','e665','e666']],
  ['🔬 Bilim Fuarı, Araştırma ve Açık Bilim','Hakem uyumu, tekrarlanabilirlik ve prototip',['e667','e668','e669','e670','e671','e672','e673','e674','e675','e676']],
  ['👩‍🏫 Akran Öğretimi ve İşbirlikçi Çalışma','Mentörlük, masa eşleşmesi ve ortak buluşma',['e677','e678','e679','e680','e681','e682','e683','e684','e685','e686']],
  ['🎵 Müzik Teorisi, Ritim ve Akustik','Koro akordu, nota seçimi ve salon akustik dengesi',['e687','e688','e689','e690','e691','e692','e693','e694','e695','e696']],
  ['🎨 Görsel Sanatlar, Renk ve Simetri','Pigment seçimi, altın çerçeve ve renk uyumu',['e697','e698','e699','e700','e701','e702','e703','e704','e705','e706']],
  ['✒️ Edebiyat, Dilbilim ve Şiir Örüntüleri','Hece uyumu, sesli eşleşme ve editör okuması',['e707','e708','e709','e710','e711','e712','e713','e714','e715','e716']],
  ['🏛️ Müze, Arkeoloji ve Kültürel Miras','Kazı örneklemi, radyokarbon ve vitrin koruma',['e717','e718','e719','e720','e721','e722','e723','e724','e725','e726']],
  ['🏅 Spor Fair-Play, Atletizm ve Takım Dengesi','Centilmenlik, kura dengesi ve süre barajı',['e727','e728','e729','e730','e731','e732','e733','e734','e735','e736']],
  ['🧗 Doğa Sporları, Dağcılık ve Güvenlik','Çift ankraj, kafa lambası ve patika emniyeti',['e737','e738','e739','e740','e741','e742','e743','e744','e745','e746']],
  ['♟️ Zekâ Oyunları, Strateji ve Turnuva Adaleti','Satranç eşleşmesi, tangram ve hakem uzlaşısı',['e747','e748','e749','e750','e751','e752','e753','e754','e755','e756']],
  ['🔢 Sayı Kuramı ve Bölünebilme Örüntüleri','Asal sayılar, modüler kalan ve bölünebilme',['e757','e758','e759','e760','e761','e762','e763','e764','e765','e766']],
  ['🔺 Özel Sayılar ve Basamak Özellikleri','Üçgensel, tam kare, Fibonacci ve palindromlar',['e767','e768','e769','e770','e771','e772','e773','e774','e775','e776']],
  ['📐 Düzlem Geometri ve Alan Oranları','İç kare, kenar payı, halka ve uzaklık olasılığı',['e777','e778','e779','e780','e781','e782','e783','e784','e785','e786']],
  ['⭕ Çember, Mesafe ve Koordinat Olasılığı','Açısal sektör, yay buluşma ve konum doğruluğu',['e787','e788','e789','e790','e791','e792','e793','e794','e795','e796']],
  ['📊 Sıra İstatistikleri ve Uç Değerler','Maksimum, minimum, medyan filtre ve yüzdelik',['e797','e798','e799','e800','e801','e802','e803','e804','e805','e806']],
  ['🔗 Ardışık Olaylar ve Seri Analizi','Markov serileri, ilk başarı ve negatif binom',['e807','e808','e809','e810','e811','e812','e813','e814','e815','e816']],
  ['⏱️ Kuyruk Sistemleri ve Hizmet Süreleri','Gişe hızı, çağrı yükü ve randevu dakikliği',['e817','e818','e819','e820','e821','e822','e823','e824','e825','e826']],
  ['🧩 Permütasyon, Eşleşme ve Dağıtım Mantığı','Düzensizlik, yan yana dizilim ve kutu doluluğu',['e827','e828','e829','e830','e831','e832','e833','e834','e835','e836']],
  ['🗳️ Anket Metodolojisi ve Örneklem Hata Payı','Örneklem hata payı, kodlama uyumu ve temsil',['e837','e838','e839','e840','e841','e842','e843','e844','e845','e846']],
  ['📦 Depo Yönetimi ve Adil Paketleme','Net ağırlık, barkod okuma ve raf dağılımı',['e847','e848','e849','e850','e851','e852','e853','e854','e855','e856']],
  ['💻 Yazılım Testi ve Dağıtık Sistemler','Birim test, quorum, fuzzing ve yük dağılımı',['e857','e858','e859','e860','e861','e862','e863','e864','e865','e866']],
  ['🏗️ Yeşil Mimari ve Sürdürülebilir Yapı','Pasif ev enerjisi, gün ışığı ve akustik konfor',['e867','e868','e869','e870','e871','e872','e873','e874','e875','e876']],
  ['🧭 Navigasyon, Haritalama ve Rotalama','Çift uydu kilidi, pusula ve yeşil rota seçimi',['e877','e878','e879','e880','e881','e882','e883','e884','e885','e886']],
  ['🕰️ Günlük Zaman Yönetimi ve Planlama','Erken kalkma, odak blokları ve çakışmayan oda',['e887','e888','e889','e890','e891','e892','e893','e894','e895','e896']],
  ['🌦️ Mevsimsel Döngüler ve Ekosistem Dengesi','Çiçeklenme, kar örtüsü ve mevsimsel tohum',['e897','e898','e899','e900','e901','e902','e903','e904','e905','e906']],
  ['🎓 Akademik Dürüstlük ve Sınav Ölçümü','Soru onayı, rubrik tutarlılığı ve anonim kod',['e907','e908','e909','e910','e911','e912','e913','e914','e915','e916']],
  ['🌟 Bilimsel Merak ve Mantık Sentezi','Üçlü doğrulama, büyük sayılar ve etik onay',['e917','e918','e919','e920','e921','e922','e923','e924','e925','e926']]
);
})();
