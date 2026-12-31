# 第 251 轮　给一张起片，三片的真向信息控制改时和换接

2026-12-28，式号 FLO。[三片改时 PSG](../physical-passage250/README.md) · [两色换接 BRD](../physical-braid250/README.md) · [首列报告 CRS](../physical-creases249/README.md) · [长管热迹 FC29](../physical-fibercut248/README.md) · [复算](check.py) · [有限引理](Audit.lean)

普通时间周长四，横长 \(T\)。设 \(q\ge3,\ h=1/q,\ r=h/4\)。在同一原圆上只给 \(X_0\)，比较 \(X_r,X_{2r}\) 的真联合和条件边缘积。把**真联合下**的条件信息密度记作 \(\iota_r\)。精确整步见 FLO4。

* **真向的一条尾控制两种换律。** FLO2 给出固定常数倍的概率比较。若 \(\iota_r^+\) 紧，PSG4 的三片改时正尾紧。BRD4 中各个双臂换接正尾，以及各相邻边在条件边缘积下的负信息尾，也同时紧。这一步用齐次正传递在任意细整步上成立。允许短热长的全迹随 \(T\) 指数增长。
* **一对辨向列已要线性信息。** 若宽 \(l\) 的开时间带能在有限横窗内辨向，任取 \(2h<4-l\)，则 \(\iota_r\) 以正概率超过 \(c_*T\)，见 FLO3。这里不要求整组活动。双底也可取，只要两底之间回程弧的正宽充分小，见 FLO29。没有将这条线性下端转给两张对径片作底的中央真向信息。
* **逐起片选近似空间。** 先给整张 \(X_0\)，再由 \(X_r\) 预测 \(X_{2r}\) 的条件律。若辨向成立，每个起片自行挑选的 \(e^{c_*T/2}\) 维线性空间仍有正的平均逼近误差，允许逐格改变空间与系数。FLO29a–c 还给时间传递的有符号低秩核及谱尾检验。
* **全迹的量词。** 固定几何的热迹紧性给固定 \(T\) 的上端。若有跨 \(T\) 的相应短热长迹比上端，则 FLO2 给所需的一致紧性。仅有固定几何上端和标准热秩有界时，四维局域、两轴正的高斯格可让 PSG4 的正尾线性逃逸。另改质量的检验甚至令单位归首热迹趋一，各固定正热长的对数全迹都是 \(o(T)\)，正尾仍可逃逸。见 FLO30–35。

## 1　原格、概率和结论

沿 [CRS §1](../physical-creases249/README.md) 的普通全尾 S1 有界支。四维各向同性基本表示 \(SU(2)\) Wilson，正键用概率 Haar、反键读逆，每个正面一次 \(\exp[-\beta(1-\mathrm{ReTr}U_p/2)]\)。保留同一裸史、指定相、共同四体积扣除、全部原时间键、点规和普通 Gauss 全迹，计全部实际整数重数。单位 \(u_j=2^ju_0\)，每单位 \(k\) 步，\((t,x,y,z)=(4,T,8,32)\)。标准空间 \((4,8,32)\) 单位热概率 \(p_i\) 满足 \(X=(\sum p_i^2)^{-1}=O(1)\)、\(X\sum p_i(Xp_i-1)^2=O(1)\)。用 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 的固定正热长上端。\(X_t\) 表示时间 \(t\) 的完整空间切向键。先固定物理几何、有限菜单及正余量，在同一共同晚外盒取充分细格，再按原限升层，合记 \(*\)。整数 \(T\) 最后增长。无 \(T=T(k)\) 的速度假设。

记
\[
\begin{gathered}
 n=16q,\qquad m=2q-2,\qquad B=100n^3,\qquad D=40n^3B,\qquad C=4D,\\
 \iota_r=i(X_r:X_{2r}\mid X_0),\quad
 F(w)=\Pr(\iota_r>w),\qquad
 i(U:V\mid Y)=\log\frac{dP_{UV\mid Y}}{d(P_{U\mid Y}\otimes P_{V\mid Y})}.
\end{gathered}                                                     \tag{FLO1}
\]
在 PSG4 的真三片 \((0,h,3h)\) 上，\(\ell\) 是相对于 \((0,2h,3h)\) 的对数密度比。在普通圆的两条半臂各放 \(h,2h,\ldots,(2q-1)h\)，反射对齐，另给两端 \(Y=(X_0,X_2)\)。\(S_j\) 是 [BRD4](../physical-braid250/README.md) 对第 \(j\) 条内邻边的交比对数，\(S=\sum_{j=1}^m S_j\)。\(i_j\) 是该边给 \(Y\) 的条件信息密度，\(i_j^\times\) 在左端取正臂、右端取负臂，故其取样律正是给 \(Y\) 的条件边缘积。所有这些量都在同一普通圆上算。每个固定 \(T\)、固定 \(w\ge1\) 有
\[
 \boxed{\quad
 \Pr\{\max(\ell,\max_j S_j,\max_j |i_j|,\max_j(-i_j^\times))>Cw\}
 \le n^2\{F(w)+5e^{-w}\}+o_*(1).
 \quad}                                                          \tag{FLO2}
\]
误差可在给定 \(T\) 后对任意预定有限的 \(w=w(T)\) 消去。只用真圆、正传递和定盒热迹。反过来，BRD3 的活动比例为 \(\alpha'>0\)，两色不合率 \(\zeta=O(e^{-cT})\) 时，记 \(c_*=c/(2mC)>0\)，则
\[
 \boxed{\quad
 \liminf_{T\to\infty}\liminf_* F(c_*T)\ge\frac{\alpha'}{n^2},\qquad
 \liminf_{T\to\infty}\liminf_* \frac{E\iota_r}{T}
       \ge \frac{c_*\alpha'}{n^2}.
 \quad}                                                          \tag{FLO3}
\]
应用时才用 [BU3–8](../physical-bulk201/README.md) 的 \(x\) 首簇、[ALS1](../physical-aliastight249/README.md) 的平移和 CRS1–10 的辨向报告。单片消失 BU28 不在假设内。常数只为明确量词，未作优化。

### 1.1　整步与归一

取 \(H=\lfloor k/q\rfloor\) 格步。正半圈从 0 起用 \(2q-1\) 步各长 \(H\)，最后一步至 \(2k\)，负半圈镜放。将每步尽量等分成四个正整步，镜放也取镜像。记每个细步的格步数为 \(d_i\)，下标按 \(n\) 循环。令
\[
 \bar d=4k/n,\quad \tau_i=d_i/\bar d,\quad
 r_1=\max d_i/k,\qquad r_2=2\min d_i/k .
                                                               \tag{FLO4}
\]
FLO1 的 \(r,2r\) 实取 \(r_1,r_2\)，其余 \(h\) 实取 \(H/k\)，\(0,2,4\) 不动。每个 \(\tau_i=1+O_n(k^{-1})\)，充分细时 \(r_1<r_2\)。在两色网内每色最大步为 \(2h+O_n(k^{-1})\)。若 \(2h<4-l\) 即可用 CRS。这里不需要 PSG1 为另一套移点程序留的较宽余量。

下文至 §5 以 \(r=4/n\) 为时间单位，整圆长 \(n\)。记 \(\mathsf A\) 为一步按本格时间首值归一的真传递，\(K_s=\mathsf A^{\bar d s}\)，\(Z_s=\operatorname{Tr}K_s\)，\(d(x)=K_n(x,x)\)。\(\mathsf A\) 自伴、正半定，整数正幂有逐点正核，纯空间磁权各分一半。非整数幂只用谱演算，未假设它保正。写 \(x_i\) 为细网第 \(i\) 片，\(s_{ij}\in(0,n)\) 为从 \(i\) 正向走到不同点 \(j\) 的长度，置
\[
 A_s(x,y)=\log\frac{K_s(x,y)}{\sqrt{d(x)d(y)}},\qquad
 A_{ij}=A_{s_{ij}}(x_i,x_j),\qquad b_i=A_{i+1,i},\quad
 E_0=\sum_i b_i,\quad g=E_0/n .                               \tag{FLO5}
\]
带对数处都取真整步。\(A_{ji}\) 与 \(A_{ij}\) 用两种互补时长。沿真圆匹配边有
\[
 E e^{-A_{ij}}\le1,\qquad E e^{A_{ij}}\le Z_{s_{ij}}/Z_n .     \tag{FLO6}
\]
第一项是 \(\langle\sqrt d,K_{n-s_{ij}}\sqrt d\rangle/Z_n\)。第二项用核的对角 Cauchy，再对两片用同一边缘 \(d/Z_n\) 的 Cauchy。因此固定 \(T\) 时 \(\sum_i|b_i|\) 紧。下文有限多项 \(O_n(k^{-1})\sum |b_i|\) 均可同时限制到 \(w\) 以下，所删概率是 \(o_*(1)\)。这一步不要求 \(Z_s\) 对 \(T\) 一致。

## 2　先在每张真圆上把对数核相加

对 \(2\le p\le n-1\) 定义
\[
 c_{i,p}=i(x_i:x_{i+p}\mid x_{i+p-1})
       = A_{i+p,i}-A_{i+p-1,i}-b_{i+p-1}.                      \tag{FLO7}
\]
第二式把三片真密度与给中间片的边缘积相除。把条件片移到时间 0 后，\(x_{i+p}\) 不晚于 \(r_1\)，\(x_i\) 不早于 \(r_2\)，因为从条件片正向至 \(x_i\) 至少两步。从 \(X_{r_1},X_{r_2}\) 分别向左、向右按真桥延伸，给起片和输入两片后两侧独立。这个随机核同时将真联合、条件边缘积送到 FLO7 的相应两律。以 \(c_{i,p}>2w\) 的事件在输入端截到 \(\iota_r\le w\) 得
\[
 \Pr(c_{i,p}>2w)\le F(w)+e^{-w},\qquad
 \Pr(c_{i,p}<-2w)\le e^{-2w}.                                \tag{FLO8}
\]
后一项只用真向。除概率至多 \(n^2(F(w)+2e^{-w})\) 外，全部 \(|c_{i,p}|\le2w\)。在此事件上沿互补弧望远镜相加，有
\[
 \left|A_{i,i+p}-E_0+\sum_{a=0}^{p-1}b_{i+a}\right|
       \le 2nw \qquad(1\le p<n).                              \tag{FLO9}
\]
到这里每步仍可有不同的 \(b_i\)。消去它们之间的差，要保留下一节的条件概率。

### 2.1　两端各截一次，如何保留同一份桥质量

给固定底，\((U,V)\) 的真联合为 \(P\)，边缘积为 \(R\)。对实标记 \(a(U),b(V)\) 及独立同律的**一对** \(U',V'\)，记
\[
 R_* = P\{a(U')\le a(U),\ b(V')\le b(V)\mid U,V\}.
\]
设 \(P\ll R\)。对任意 \(v>0\) 有
\[
 P\{R_*<e^{-3v},\ \log(dP/dR)\le v\}\le3e^{-v}.             \tag{FLO10}
\]
证明时给两标记各加独立的平局随机数，按边缘分位化成两个均匀坐标。它们的左下矩形质量至多为原来的 \(R_*\)。写联合分布函数为 \(G\)，取 \(M=\lceil e^{2v}\rceil\)、\(\delta=e^{-3v}\)，令 \(y_j=\max\{y:G(j/M,y)\le\delta\}\)。均匀边缘使 \(G\) 连续且 \(y_j\) 不增。在第 \(j\) 个竖条 \((j/M,(j+1)/M]\) 中，坏点第二坐标至多 \(y_j\)。低于或等于 \(y_{j+1}\) 的部分真质量至多 \(\delta\)，其余部分的积质量至多 \((y_j-y_{j+1})/M\)。删掉原密度比大于 \(e^v\) 的样本后，后者只乘 \(e^v\)，总费用 \(M\delta+e^v/M\le3e^{-v}\)。这也适用于有原子的底和标记。

对 \(3\le p\le n/2\) 取 \(j=i+p\)，沿正向弧给定 \(x=x_i,y=x_j\)。真桥的首尾内片为 \(a=x_{i+1},b=x_{j-1}\)。它们对条件边缘积的信息密度为
\[
 A_{i+1,j-1}+A_{ij}-A_{i,j-1}-A_{i+1,j}.                      \tag{FLO11}
\]
用 FLO9 所有 \(b\) 抵消，绝对值至多 \(8nw\)。定义
\[
 V_i=A_{i,i+1}-b_i,\qquad
 L_s(x,a)=\log\frac{K_s(x,a)}{K_{n-s}(x,a)} .
\]
FLO10 的两个实标记分别用 \(L_{\tau_i}(x,a)\)、\(L_{\tau_{j-1}}(y,b)\)，实得值为 \(V_i,V_{j-1}\)。取 \(v=8nw\)，对各桥并集。除前述坏集和额外概率至多 \(3n^2e^{-8nw}\) 外，每条这样的桥有
\[
 R_{ij}:=\Pr\{L_{\tau_i}(x,a')\le V_i,\ 
       L_{\tau_{j-1}}(y,b')\le V_{j-1}\mid x,y;\ V_i,V_{j-1}\}
       \ \ge e^{-24nw}.                                       \tag{FLO12}
\]
这里 \((a',b')\) 给两端后从该臂**另抽一条完整真桥**。两阈值取原样本值并固定。并集时只在原好集用 FLO11 逐点排掉高密度比一项，从未给好集再宣称两个内点独立。

## 3　三步桥迫使各步共用一个斜率

记
\[
 u(a')=\frac{K_{\tau_i}(x,a')}{\sqrt{d(x)}}1_{\{L_{\tau_i}(x,a')\le V_i\}},
 \qquad
 v(b')=\frac{K_{\tau_{j-1}}(y,b')}{\sqrt{d(y)}}1_{\{L_{\tau_{j-1}}(y,b')\le V_{j-1}\}} .
\]
直接乘核并按原片底积分得
\[
 \begin{aligned}
 \|u\|^2&\le e^{V_i},\qquad \|K_{n/2-\tau_i}u\|\le1,\\
 \|v\|^2&\le e^{V_{j-1}},\qquad \|K_{n/2-\tau_{j-1}}v\|\le1,\\
 \langle u,K_{s_{ij}-\tau_i-\tau_{j-1}}v\rangle
       &=e^{A_{ij}}R_{ij}.
 \end{aligned}                                                \tag{FLO13}
\]
第一项在截取处用 \(K_{\tau_i}^2(x,a')\le e^{V_i}K_{\tau_i}(x,a')K_{n-\tau_i}(x,a')\)，这里平方指核值。第二项先丢指示，再用 \(K_{n/2}(x,\cdot)\) 的范数平方恰为 \(d(x)\)。中间时长处的范数对数凸，由非负谱的 Hölder 不等式可得。

专用 \(j=i+3\)。把中间一步 \(\tau_{i+1}\) 依比例分给两个范数，比例因子为 \(1-\lambda\)，其中
\[
 \lambda=1-\frac{\tau_{i+1}}{n-\tau_i-\tau_{i+2}},
 \qquad
 A_{i,i+3}-24nw\le \lambda(V_i+V_{i+2})/2.                   \tag{FLO14}
\]
代入 FLO9 和 \(|V_i-E_0+2b_i|\le 2nw\)。把 \(\lambda\) 换成 \((n-3)/(n-2)\) 的误差按 FLO6 限到 \(w\)。整理得
\[
 \begin{split}
 E_0-b_i-b_{i+1}-b_{i+2}
 &\le\frac{n-3}{n-2}(E_0-b_i-b_{i+2})+30nw,\\
 D_i:=b_i+(n-2)b_{i+1}+b_{i+2}-E_0&\ge-30n^2 w,
 \qquad \sum_i D_i=0 .
 \end{split}                                                   \tag{FLO15}
\]
故 \(|D_i|\le30n^3w\)。取 \(|b_{i+1}-g|\) 最大处，中项系数 \(n-2\) 比两旁之和大 \(n-4\)，得
\[
 \max_i |b_i-g|\le\frac{30n^3 w}{n-4}\le60n^2 w .
                                                               \tag{FLO16}
\]
回代 FLO9，实际整步与名义整步之差仍按 FLO6 取。于是同一好集上有
\[
 \boxed{\quad |A_{ij}-(n-s_{ij})g|\le Bw,\qquad
              |V_i-(n-2\tau_i)g|\le Bw .\quad}                \tag{FLO17}
\]
例如第一项的费用至多 \((2n+60n^3+1)w\)。斜率 \(g\) 由**本次真样本**算出，既未设它有界，也未让后续试验重抽斜率。FLO17 只涉及真样本上与实际距离匹配的核值。

## 4　同一对片，改成另一正时长

仍用 FLO13，选 \(4\le p\le n/2,\ j=i+p\)。给任意真整步时长 \(a\in[7/2,n/2+1/4]\)，下证
\[
 \boxed{\qquad A_a(x_i,x_j)\ \ge\ (n-a)g-Dw .\qquad}          \tag{FLO18}
\]
左边用实际相距 \(s_{ij}\) 的两个片值，核的时长另取 \(a\)。这条下端可同时用于所有这样的 \(a\)。只要求 \(k\) 在固定 \(n,w\) 后充分大。

### 4.1　把倾斜后的两个范数都限制在一以内

令
\[
 \widetilde K_z=e^{gz}K_z,\quad
 U=e^{-(n/2-\tau_i)g-Bw/2}u,\qquad
 V=e^{-(n/2-\tau_{j-1})g-Bw/2}v,\qquad
 f(z)=\langle U,\widetilde K_z V\rangle .
                                                               \tag{FLO19}
\]
设 \(L=3n/4\)。FLO13、17 和谱对数凸性给 \(0\le t\le L/2\) 上
\(\|\widetilde K_t U\|,\|\widetilde K_t V\|\le1\)，因为 \(L/2\) 小于两边的 \(n/2-\tau\)。谱演算给 \(f\) 在 \(0<\Re z<L\) 全纯且 \(|f|\le1\)，把实部平分给两向量，虚部只用模一。零谱在正实部取零，\(t=0\) 的范数直接用恒等算子。未设 \(\|\widetilde K_t\|\le1\)。

置 \(s=s_{ij}-\tau_i-\tau_{j-1},\ t=a-\tau_i-\tau_{j-1}\)。充分细时 \(1\le s,t\le n/2\)。由 FLO12、13、17，
\[
 f(s)=e^{A_{ij}-(n-s_{ij})g-Bw}R_{ij}\ge e^{-3Bw},
 \qquad 0\le f(t)\le e^{A_a(x_i,x_j)-(n-a)g-Bw}.              \tag{FLO20}
\]
后一项用真整步正核丢掉两个截断。

### 4.2　从一点的小值传到一段时长

若 \(t/2\le z\le t\)，且 \(\bar d z\) 为正偶数，令
\(P=\widetilde K_{z/2}U,\ Q=\widetilde K_{z/2}V,\ W=\sqrt{PQ}\)，逐点取根。则 \(P,Q\) 都非负，\(f(z)=\|W\|^2\)。Cauchy 给
\[
 \max(\langle W,P\rangle,\langle W,Q\rangle)\ge f(z),\qquad
 \langle W,\widetilde K_{t-z} W\rangle\le f(t).                \tag{FLO21}
\]
前式用 \(\int PQ=\int\sqrt{(WP)(WQ)}\)。后式在非负对称核上把 \(P(x)Q(y)\) 和 \(Q(x)P(y)\) 取几何平均，\(t=z\) 时直接相等。另有
\[
 \langle W,P\rangle=
 \langle\widetilde K_{(t-z)/2}W,\widetilde K_{(2z-t)/2}U\rangle
 \le\sqrt{f(t)},\qquad
 \boxed{\quad f(z)^2\le f(t).\quad}                           \tag{FLO22}
\]
对 \(Q\) 同理。分半后的幂只需谱范数控制，未给非整数幂套逐点正性。单靠一个解析函数在一点小，不能得到 FLO22。

### 4.3　由这段回到真时刻

取 \(N=\lceil 8n^2Bw\rceil\)。在 \([5t/8,7t/8]\) 中取 \(N\) 个 \(\bar d z_j\) 为正偶数的点，满足 \(|z_i-z_j|\ge |i-j|/(8N)\)。只需把等分中点移至最近偶格，因 \(t\ge1\)，充分细时可对全部 \(t\) 同时做到。条带映到上半平面用 \(z\mapsto e^{\pi\mathrm i z/L}\)。记
\[
 b_u(z)=\frac{e^{\pi\mathrm i z/L}-e^{\pi\mathrm i u/L}}
               {e^{\pi\mathrm i z/L}-e^{-\pi\mathrm i u/L}},
 \quad
 d_L(v,u)=|b_u(v)|
 =\frac{|\sin(\pi(v-u)/(2L))|}{\sin(\pi(v+u)/(2L))}.
\]
这里 \(u,v\) 是条带中实点。令 \(B_j(z)=\prod_{\ell\ne j}b_{z_\ell}(z)\)，从 \(f\) 减去
\(\sum_j f(z_j) B_j(z)/B_j(z_j)\)。余项在全部节点为零。映到单位圆盘后，逐个除相应的零点因子不增上确界范数，因在半径趋一的圆上因子模一致趋一，且内点奇点可去。故
\[
 |f(s)|\le
 2\sqrt{f(t)}\sum_j |B_j(z_j)|^{-1}+\prod_j d_L(s,z_j).
                                                               \tag{FLO23}
\]
所有实点都在 \([1/2,L-1/2]\)。由正弦弦线下界，
\[
 1-d_L(v,u)^2=
 \frac{\sin(\pi v/L)\sin(\pi u/L)}
      {\sin^2(\pi(v+u)/(2L))}\ge L^{-2},\qquad
 d_L(v,u)\ge |v-u|/L .
\]
于是
\[
 \sum_j|B_j(z_j)|^{-1}
 \le\frac{(16NL)^{N-1}}{(N-1)!}\le(100n)^N,\qquad
 \prod_jd_L(s,z_j)\le e^{-N/(2L^2)}\le e^{-4Bw}.               \tag{FLO24}
\]
阶乘下端用从 1 到 \(N-1\) 积分 \(\log x\)。若 \(f(t)\le e^{-Dw}\)，第一项至多 \(2e^{-11n^3Bw}\)，用 \(N\le9n^2Bw,\ \log(100n)\le n\)。连同第二项小于 \(e^{-3Bw}\)，与 FLO20 矛盾。这证明 FLO18。节点数可随给定的 \(T,w\) 增大。没有从星限后的某一只算子取小数次幂再断言保正。

## 5　回到一次改时和两臂换接

把 \(H/\bar d\) 记作 \(a\)。PSG4 在真样本上是
\[
 \ell=A_a(u,z)+A_{2a}(z,v)-A_{2a}(u,z)-A_a(z,v),\qquad
 (u,z,v)=(x_0,x_4,x_{12}).                                   \tag{FLO25}
\]
两正项匹配，取 FLO17。两负项用 FLO18，\(p=4,8\)。公共斜率的系数抵消，故 \(\ell\le 2(B+D)w\)。两臂内邻边的两个真项匹配，两个交叉项取实际较短弧定向，细步数介于 12 和 \(n/2\) 之间，目标时长同为 \(a\)。故 \(S_j\le 2(B+D)w\)。对 \(i_j\) 四项都匹配。对 \(i_j^\times\)，设正臂左端 \(x\) 在时刻 \(u_0\)，负臂右端 \(z'\) 在反向时刻 \(u_0+a\)，两底 \(A=x_0,\ B'=x_{n/2}\)。则
\[
 i_j^\times=A_a(x,z')+A_{n/2}(A,B')-
        A_{n/2-u_0}(x,B')-A_{u_0+a}(A,z').                    \tag{FLO26}
\]
只有首项需用 FLO18，故 \(-i_j^\times\le(D+3B)w\)。这里取同一真圆两臂，\(Y\) 的权无需另换。合并 FLO8、12、17 的例外率即 FLO2。

若开带能分开一对互为时间反射的首列，沿共同提取给 \(\alpha'\ge2/r_x\)，其中 \(r_x\) 是 \(x\) 首列数。由 BRD3，存在两色严格反对称报告 \(s_0,s_1\)，\(d_0=\Pr(s_0\ne0)=\alpha'+O(e^{-cT})\)，\(\Pr(s_0\ne s_1)=\zeta=O(e^{-cT})\)。给底只交换两臂的第二色，真联合除对调联合的对数是 \(S\)。同报非零事件经对调落进不合事件。直接截到 \(S\le cT/2\) 得
\[
 d_0-(1+e^{cT/2})\zeta\le\Pr(S>cT/2)
     \le n^2\{F(c_*T)+5e^{-c_*T}\}+o_*(1).                   \tag{FLO27}
\]
每个固定 \(T\) 先取星下限，最后增长 \(T\)。真向有 \(E\iota_r^-\le1\)，故得 FLO3。这里对一条固定圆上的整次交换付款。逐次改时的误差递推本身没有给正比例样本上的线性门槛。

### 5.1　给第二张起片能保留多少

本小节用原物理时间，写 \(\mathcal Z_s=Z_{s/r}\)，取 [CRS20–21](../physical-creases249/README.md) 的 \(b(s)\)，与 FLO5 的 \(b_i\) 区分。它是核除以两端原片边缘几何平均的对数真均值，离散凸且不增。于是
\[
 0\le E\iota_r=b(r_2-r_1)+b(4)-b(r_2)-b(4-r_1)
      \le\log(\mathcal Z_{r_2-r_1}/\mathcal Z_4).              \tag{FLO28}
\]
若右端在一列 \(T\) 上一致有界，\(F(w)\le(E\iota_r+1)/w\) 即给 FLO2 的紧性。若右端沿一列为 \(o(T)\)，FLO3 已排除所设辨向。FC29 的 \(O(T)\) 上端本身不够。

取 \(L_0=4-\eta\)，\(0<\eta\le1/2\) 固定，实际取整使回程弧长度仍为 \(\eta+o(1)\)。再给 \(X_{L_0}\) 后，原密度逐点分成
\[
 \begin{split}
 \iota_r &= i(X_{r_1}:X_{r_2}\mid X_0,X_{L_0})+J_\eta,\qquad
 J_\eta=i(X_{r_1}:X_{L_0}\mid X_0),\\
 0\le E J_\eta
 &= b(L_0-r_1)+b(4)-b(L_0)-b(4-r_1)\\
 &\le (\eta+o(1))\log(\mathcal Z_1/\mathcal Z_4).
 \end{split}                                                   \tag{FLO29}
\]
第一行用给 \(X_0,X_{r_2}\) 后两边独立。末行先丢掉 \(b(4)-b(L_0)\le0\)，再以 \([1,2]\) 上的负斜率绝对值控制 \([L_0-r_1,4-r_1]\) 上的下降。由 FC29 有 \(\limsup_*\log(\mathcal Z_1/\mathcal Z_4)\le C_1T\)。取 \(\eta>0\) 足够小使 \(2\eta C_1/c_*<\alpha'/(2n^2)\)。由 \(EJ_\eta^-\le1\) 及 FLO3，双底第一项超过 \(c_*T/2\) 的概率下限至少 \(\alpha'/(2n^2)\)。

同一只长 \(L_0\) 的桥还可把这两片移到间距不变、关于中点对称的位置。均值由 BRD8 的凸性计算只增，整步取最居中的两个位置即可。均值的线性下端在这里也给正比例样本的线性下端。确实中央真信息密度是四个匹配 \(A\) 的有号和，FLO6 和 FC29 给任一固定正间距下的上尾 \(4\exp(C_2 T-v/4)\)（门槛 \(v\)），对充分晚格一致。积分到某个固定大倍数 \(M T\) 以上的尾至多 \(16e^{C_2T-MT/4}\)。把剩余期望分在小线性门槛以下及该门槛到 \(MT\) 之间即得。此处 \(\eta\) 可依见证，不能据此令 \(\eta=2\)。

### 5.2　先给整张起片，再选任意有符号的有限维近似

先固定 \(X_0=y\)，\(X_{r_1},X_{r_2}\) 的条件边缘为 \(\alpha,\beta\)，仍用原物理时间。设 \(s=r_2-r_1\)，写 \(T_t=K_{t/r}\)。给 \(X_{r_1}=a\) 后 \(X_{r_2}\) 相对 \(\beta\) 的条件密度是
\[
 G_y(a,b)=\frac{T_s(a,b)T_4(y,y)}
                {T_{4-r_1}(a,y)T_{r_2}(b,y)} .
\]
对任意维数至多 \(N\) 的实线性空间 \(V_y\subset L^1(\beta)\)，有
\[
 \boxed{\quad
 \int \operatorname{dist}_{1}(G_y(a,\cdot),V_y)\,d\alpha(a)
 \ge \Pr(\iota_r>v\mid X_0=y)-N e^{-v}.
 \quad}                                                       \tag{FLO29a}
\]
若只用概率密度行近似，可将左边改为行的 TV 误差均值，常数不减。各个 \(y\) 可以另选空间，行系数还可依 \(a\)。

证明。令 \(A=\{G_y>e^v\}\)，每列的 \(\alpha\) 质量 \(\alpha(A^b)\le e^{-v}\) 几乎处处。取 \(V_y\) 的闭单位球内使坐标行列式绝对值最大的基 \(u_1,\ldots,u_d\)，\(d\le N\)。有限维紧性给出最大值。逐列替换可见每个单位球向量按此基的各系数绝对值至多一。零空间取空基。令
\[
 p(a)=\int_{A_a}G_y(a,b)d\beta(b),\qquad
 q(a)=\min\left(1,\sum_j\int_{A_a}|u_j|d\beta\right).
\]
任意拟合行 \(R\in V_y\) 有 \(\int_{A_a}|R|d\beta\le q(a)\|R\|_1\)。若 \(\|R\|_1\le1\)，在 \(A_a\) 上的误差至少 \(p(a)-q(a)\)。若 \(\|R\|_1>1\)，在补集的误差至少 \(\|R\|_1(1-q(a))-(1-p(a))\)，仍不小于 \(p(a)-q(a)\)。概率行可直接用 \(A_a\) 测 TV。积分并用 \(\int q\,d\alpha\le Ne^{-v}\) 即证。逐底下界无需给一族最优基选取可测代表，合并时对实际可测的近似行积分。

特别地，取每底任一普通分离秩至多 \(N\) 的实核 \(R_y(a,b)\) 去近似 \(T_s(a,b)\)。除以相同的两端单变量因子不增加秩。用实际端点权消去分母，
\[
 \frac{\int |T_s(a,b)-R_y(a,b)|T_{r_1}(y,a)T_{4-r_2}(b,y)
                  \,dy\,da\,db}{\mathcal Z_4}\ge F(v)-Ne^{-v}.
                                                               \tag{FLO29b}
\]
有限误差时几乎所有拟合行可积，取其线性张成即可。若用无 \(y\) 依赖的前 \(N\) 个实谱列截断，以两端核的 Hilbert–Schmidt 范数作 Cauchy。记 \(\lambda_i(s)\) 为 \(T_s\) 的特征值，降序含重数，则
\[
 \boxed{\quad
 \frac{\mathcal Z_{8-2s}}{\mathcal Z_4^2}
        \sum_{i>N}\lambda_i(s)^2
       \ge (F(v)-Ne^{-v})_+^2 .
 \quad}                                                       \tag{FLO29c}
\]
取 \(v=c_*T,N=\lfloor e^{c_*T/2}\rfloor\)，记 \(p_0=\alpha'/n^2\)。FLO3 使 FLO29b 的左端下限至少 \(p_0\)，FLO29c 的下限至少为其平方。还有一个逐底结论。取 \(\Pr(\iota_r>v\mid X_0=y)\ge p_0/2\) 的起片集，其真概率下限至少 \(p_0/2\)，因为该条件概率至多一。充分大 \(T\) 时，对这集合中的几乎每个 \(y\)，FLO29a 的左端对**所有**维数不超过 \(N\) 的 \(V_y\) 同时至少为 \(p_0/3\)。没有要求拟合核逐点受真核支配，亦未把大分离秩解作接近一的奇异值数。

### 5.3　截断后的正阶矩

令 \(M\) 为 FLO2 中取最大值再取正部，\(R=\mathcal Z_{r_2-r_1}/\mathcal Z_4\)。由 FLO7 同型的三项式和 FLO6，\(F(w)\le(R+2)e^{-w/3}\)。故 \(0<\gamma<1/(3C)\)、截顶高度 \(b>0\) 时
\[
 \limsup_* E e^{\gamma\min(M,b)}
 \le e^{\gamma C}+
 \frac{n^2\gamma}{1/(3C)-\gamma}\,(\limsup_*R+7).              \tag{FLO29d}
\]
在 \([C,b]\) 积分 \( \gamma e^{\gamma u}\Pr(M>u)\) 即得，固定 \(T,b\) 后可用有界反向 Fatou，或将区间先作固定有限分割。\(b\) 可取任意给定的 \(b(T)\)，包括 PSG10 用的固定斜率。没有把未截断矩的上限移过星限。

## 6　反查　两轴正的局域格也能使改时正尾逃逸

以下只检验由正传递、标准热秩、紧盒全迹和多时间条件信息本身推出一致紧性的推理。沿 [ET §10.2](../physical-thermal203/README.md) 的四维各向同性实标量格，取普通周期，物理边长 \((4,T,8,32)\)，格距 \(1/k\)，正质量 \(\mu\)，作用为
\[
 \frac1{2k^4}\sum_z\left(\mu^2\phi_z^2+
                       k^2\sum_{\nu=1}^4(\phi_{z+e_\nu}-\phi_z)^2\right).
                                                               \tag{FLO30}
\]
沿任一轴的传递是高斯卷积两边乘相同正函数，自伴、正半定、逐点严格正。沿时间取实正交空间频率，空间范数含格体积。写 \(p=(j_x/T,j_y/8,j_z/32)\) 为周期频率，对称代表各取一次，每对相反的非自反频率给两个实模。每模的
\[
 \Omega_p^2=\mu^2+4k^2\sum_{\nu}\sin^2(\pi p_\nu/k),\qquad
 \omega_p=2k\,\operatorname{arsinh}(\Omega_p/(2k)),\qquad
 \mathcal Z_s=\prod_p(1-e^{-s\omega_p})^{-1}.                  \tag{FLO31}
\]
确实一步的二次型是 \(k(x-y)^2/2+\Omega_p^2(x^2+y^2)/(4k)\)。设 \(v=e^{-\omega_p/k}\)，将坐标乘 \(\sqrt{k(1-v^2)/v}\)，则 \((v+v^{-1})/2=1+\Omega_p^2/(2k^2)\)。以标准正态作片底，除首值后得到条件正态均值 \(vx\)、方差 \(1-v^2\) 的密度相对该底的核。相邻核直接卷积即把 \(v\) 相乘，故每个有限格还有逐点严格正的连续时间半群。取对角积分得 FLO31，不删任何模。

固定 \(T,\mu\) 先细格，\(\omega_p\to\sqrt{\mu^2+4\pi^2|p|^2}\)。因 \(2k|\sin(\pi p_\nu/k)|\ge4|p_\nu|\)，当 \(k\ge\mu\) 时 \(\omega_p\ge c\sqrt{\mu^2+|p|^2}\) 有绝对 \(c>0\)，可用指数可和上端传限。固定 \(\mu=1\) 时每个 \(s>0\) 有 \(\log\mathcal Z_s\le C_sT\)。标准空间的 \(X=\mathcal Z_1^2/\mathcal Z_2\) 有界，另一热概率条件由 \(p_i\le1\) 得到。横轴空间正是 \((4,8,32)\)，首值单重且余隙固定。以下还计算同底条件判别，局部格的转移分解对两轴同时成立。

### 6.1　给两端后只剩一维高斯移位

对每个实模令 \(\xi=e^{-h\omega_p}\)、\(\rho=e^{-(4-3h)\omega_p}\)，仍把 \(h\) 按真整步读。共同两端记为 \(u,v\)，中片为 \(z\)。在 PSG4 的 \(P,Q\) 下，\(z\) 给两端的方差相同，均值分别为 \(M(u,v)\)、\(M(v,u)\)。直接平方配方得
\[
 \begin{split}
 V&=\frac{(1-\xi^2)(1-\xi^4)}{1-\xi^6},\qquad
 M(u,v)=\frac{\xi(1-\xi^4)u+\xi^2(1-\xi^2)v}{1-\xi^6},\\
 M(u,v)-M(v,u)&=a(u-v),\qquad a=\frac{\xi}{1+\xi+\xi^2},\\
 \sigma^2=\operatorname{Var}(u-v)&=
       \frac{2(1-\xi^3)(1-\rho)}{1-\xi^3\rho}.
 \end{split}                                                   \tag{FLO32}
\]
最后一式也可由两端的密度 \(p_{\xi^3}(v\mid u)p_\rho(u\mid v)\) 求差坐标方差，\(p_b\) 表均值系数 \(b\) 的正态转移。真律下 \(Z=(u-v)/\sigma,\ W=(z-M(u,v))/\sqrt V\) 是独立标准正态。令 \(\lambda_p=a^2\sigma^2/V\)，则
\[
 \ell=\sum_p\left(\tfrac12\lambda_p Z_p^2+\sqrt{\lambda_p}Z_p W_p\right),\qquad
 E_P(e^{-\ell/2}\mid(u_p,v_p)_p)=e^{-\sum_p\lambda_p Z_p^2/8},
 \qquad E_P e^{-\ell/2}=\prod_p(1+\lambda_p/4)^{-1/2}.          \tag{FLO33}
\]
先积 \(W_p\) 再积 \(Z_p\)。这给同底桥亲和度的实得底分布，同时给全三片的判别率。

质量一时，仅 \(p_y=p_z=0,\ |p_x|\le1\) 已有 \(2T+1\) 个实模。充分细格上，这一带的 \(\omega_p\) 落在固定正紧区间，由 FLO32 每个 \(\lambda_p\ge c_h>0\)。反过来全部 \(\lambda_p\le C_h e^{-2h\omega_p}\)。故存在 \(a_h,b_h>0\) 使
\[
 \Pr_P(\ell\le a_h T)\le e^{-b_h T},\qquad
 E_P\ell=\tfrac12\sum_p\lambda_p=O_h(T).                         \tag{FLO34}
\]
第一项用 FLO33 乘 \(e^{a_h T/2}\)。同底亲和度的平均也指数下降，按 Markov，除指数小的一批实得端点外，条件亲和度指数小。此场只有一个横轴首列。它通过 PSG 正尾必要检验，仍无所设辨向列，说明该检验单向使用。

### 6.2　连单位热迹趋一也不强制正尾紧

单独改变上例的质量为 \(\mu_T=2\log T\)，\(T\ge3\)。每一几何仍有两轴正转移，**这里质量随横长改动**。固定 \(T\) 先细格，按连续化的频率和计算。半径 \(j+1\) 内的模数至多 \(C T(j+2)^3\)，先加 \(|p|\le\mu_T\)，再按 \(\mu_T+j<|p|\le\mu_T+j+1\) 分层，得
\[
 \begin{aligned}
 \log\mathcal Z_s &\le C_s T(1+\mu_T)^3e^{-s\mu_T}
     =o(T) \qquad (s>0),\qquad \mathcal Z_1\to1,\\
 \limsup_*\Pr_P(\ell\le a_h T^{1-4h})
     &\le e^{-b_h T^{1-4h}}\qquad (h<1/4),\qquad
 \limsup_* E_P\ell^+=o(T).
 \end{aligned}                                                   \tag{FLO35}
\]
第二行的 \(*\) 只指本例固定 \(T\) 的细格限。第一行中壳层用 \(\omega_p\ge 2\pi|p|\)。原有低带则有 \(\mu_T\le\omega_p\le\mu_T+2\pi\)，故 \(\lambda_p\ge c_h T^{-4h}\)，套 FLO33。正部上端用 \(E_P\ell^-\le1\)、FLO34 的均值恒等式及同样分层。即使按长盒自身也有 \(X\to1\)，仍可能有趋无穷但次线性的改时对数密度比。FLO3 的线性门槛能分出这种情形。

## 7　适用边界与复算

* **正向衔接。** 在给定带宽内，有任意一对辨向列就要通过 FLO3 和 FLO29。若有一列任意大的 \(T\) 在同一提取上给 \(E\iota_r=o(T)\)，或每个固定正斜率的真实超限率都趋零，即排除这项辨向。也可直接用 FLO28 的迹比。仅知固定 \(T\) 的紧性，或只量 \(X_0,X_2\) 已固定后的一个信息量，不足以使用这里的反向检验。未取得原 Wilson 史中所需上端，未推出指定相物理正隙。
* **怀疑派核查。** FLO10 只在逐底真律上使用。FLO17 控制匹配时长，改时的下界另靠 FLO18，不能把两步合成对复核的逐点正性。FLO34 是同一局域高斯格的两轴结果，不具备四维 Wilson 原史、点规及 BU28 的单片消失。FLO35 更放开了随 \(T\) 的同裸史约束。两例均未把真实物理单位沿原提取升层。
* **三类对照。** 紧致 \(U(1)\) 要保留平坦角与通量，[三色自由 Maxwell](../physical-bandfree237/README.md) 的非零纵模在 \(x=Y\) 时有 \(YE=2\pi\)，固定 \(Y\) 再放长 \(x\) 时趋零。FLO30 的正质量标量不代表这些模。伴随 Banks–Zaks 候选及热边界 \(\mathcal N=4\) 要另核普通正全迹、边界条件和各轴转移，量纲计数不给 FLO3 的反向上端。固定厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界检验有 \(Z_c/u_j\to0\)，与此处先同升正形状的限序不同，横簇余隙和指数报告须另查。

从项目根运行

~~~bash
python3 -IB math_tools/handoffs/2026-12-15/physical-flow251/check.py --lean
~~~

使用 Python 3 标准库，选项再读已装的 Lean 4.32.0 和 VerifiedCore 中已有的 Mathlib 缓存。不下载、不构建底库、不生成数据。没有生产系综采样。输入全在脚本中。除单位圆上的复数及三角函数核对外均用整数或有理数。

| 范围 | 复算内容 |
|---|---|
| FLO4–9 | \(q=3,\ldots,23\) 的 1,092 张取整网、64,736 对交叉位置。两态、三态非均匀首向量正传递的 5,600 项真律与条件积推送及 1,120 组尾。1,152 条二元整圆路径中 8,960 个起点、52,224 次三片相除，非等步也查 |
| FLO10–16 | 含严格反序和并列的 2,700 组双分位事件。6,208 组截断真桥逐项核联合质量、条件密度比和范数，其中 3,104 组三步不等式按整数次幂核验 |
| FLO19–24 | 24,108 组有限谱正性传播，含倾斜后算子范数大于一。29,900 项条带距离、正弦和节点比较，浮点等式容差 \(10^{-12}\)。另以有理数核阶乘上界 |
| FLO25–29c | 12 步普通圆全部 4,096 条二元路径、16,384 条内邻边，逐项核整次换接。3,880 组四片密度核第二底的分解。5、8、13 态刷新传递的 1,872 组逐底有符号行误差，216 组谱尾比较，其中 43 组下端严格正 |
| FLO30–35 | 495 张单实模精度矩阵。直接取 Schur 补核端点差方差、两种中点均值、普通迹分母和几何平均精度行列式，核实 FLO33 的亲和度因子 |
| [Audit.lean](Audit.lean) | 41 条有限和及标量引理，含三步整理、循环和、对角占优、正对称核的几何平均、改时抵消和有符号行估计。逐名核公理输出，只允许 propext、Classical.choice、Quot.sound |

有限枚举用于核查各个等式和比较，未以小格代替 FLO23 所需的充分细格。真桥的条件积分、条带全纯性、谱幂、渐近高斯频率和及四维物理限序由正文论证，未作整体形式化。
