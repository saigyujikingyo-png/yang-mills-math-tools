# 第 117 轮　单层费用的传递与热秩纪录的分段计费

沿用 [#115 L1](../physical-scaling115/CLOSE.md) 的同一 Wilson 历史、原群和表示、全部 Gauss 谱、正整数重数、整数平移、普通轴和斜轴转移、真实换基及共同四体积减法。先在每个有限物理前缀按原次序加细、扩盒，随后在所得实表上改变长度。下文引用的聚点谱引理及 [BRIDGE](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 的相传递仍是条件。**本页不给 \(X_nJ_n\) 任何全尾增长上端。** 没有从原作用验证所给验收式。

主要结论是 (WT2)。在指定费用门槛以下，热秩每增加一个固定倍数，必须在相近的热秩处多次读到正截面压强，或多次进入一个**有限**费用区间。超门槛的那些纪录按它们实际越过的区间另计。§4 证明这一点。§5 给无需全尾一致上界的逆否检验，§6 量化相应长圆的代价。仍未排除正压强纪录本身。

## 1　结论与可直接读取的量

取 \(u_n=2^nu_0,\ S_*=(4,8,32)\)。以 \(u_n\) 为单位，记
\[
 Z_n(t;S)=\sum_i e^{t(a_n(S)-w_{ni}(S))},\quad
 K_n(t;S)=e^{-ta_n(S)}Z_n(t;S),\quad w_{n1}=0,\quad
 a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_nS).
\]
省略空间时取 \(S_*\)。令 \(b_n=a_n(1,1,1)\)，
\(q_n=u_n^4P(\infty,\infty,u_n,u_n)\)。其余符号采用
[#116 RECORDS](../physical-spectra116/RECORDS.md) 的热概率，另以 \(E_n\) 记整层费用，
\[
 \begin{split}
 A_n&=K_n(1),\quad X_n=A_n^2/K_n(2),\qquad H_n=\max_{0\le i\le n}X_i,\\
 J_n(T)&=\tfrac12\log[K_n(1)K_n(T)]-\log K_n((1+T)/2),\quad
 J_n=J_n(32),\qquad E_n=X_nJ_n,\\
 p_{ni}&=e^{-w_{ni}}/A_n,\qquad z_{ni}=X_np_{ni}-1,\qquad
 d_n=\max_i z_{ni}=A_n/K_n(2)-1 .
 \end{split}
\]
下文的 \(E_n\) 与各谱根能量分开。所有对数均为自然对数。

**单层传递。** 有绝对常数 \(C\) 使
\[
 \boxed{\quad |X_{n+1}-X_n|+E_{n+1}
              \le C E_n(1+E_n)^{15}\qquad (n\ge0).\quad}               \tag{WT1}
\]
单独的热秩增量还有 \(|X_{n+1}-X_n|\le C E_n(1+E_n)^{14}\)。对任意间隔有界的无穷层列，整层费用有界与沿该列有界等价，趋零时也同样等价。这只须迭代固定有限次。WT1 的输入只有本层费用。WT7a 给每一步 \(X_{n+1}\le X_n^{15}\)，加压强比较可用 WT7d 降至 \(277/32\)，WT7b 在 \(J_n\to0,\ d_n=O(1)\) 时将传递改成线性，WT7c 从本层费用上控本层与上一层的原压强。§7 在可约的四轴整数谱表上给出 WT1 总幂次 16 的匹配下端。

**只向刷新纪录的部分计费。** 任定有限的 \(B\ge1\)。存在 \(C,K<\infty,\ c>0\)，允许依赖 \(B\) 和运行，\(K>B\)。写
\[
 \begin{split}
 \mathcal R&=\{j:H_j-X_j\le C\},\\
 \mathcal P&=\{j\in\mathcal R:E_j\le B,\ d_j\ge c,\ q_{j+5}\ge c\},\\
 \mathcal A&=\{j\in\mathcal R:B<E_j\le K\}.
 \end{split}
\]
对每个有限值非负非增函数 \(f:[1,\infty)\to[0,\infty)\) 和每个 \(N\) 有
\[
 \boxed{\quad
 \sum_{\substack{1\le n\le N\\E_n\le B}}
          \int_{H_{n-1}}^{H_n} f(t)\,dt
 \ \le\ C f(1)+
 C\!\!\sum_{\substack{0\le j\le N\\j\in\mathcal P\cup\mathcal A}}
                      f\big(\max(1,X_j-C)\big) .\quad}             \tag{WT2}
\]
在 \(\mathcal P\) 中可另限 \(j+5\le N\)。还可把 \(\mathcal A\) 限于有相邻一层费用至多 \(B\) 的位置，邻层取在 \([0,N]\) 中。右边全部删去 \(q\) 条件仍真，只须一只空间上的普通迹。更细的区间版见 §4。

记超门槛的纪录增量
\[
 \mathcal D_B(N)=
      \sum_{\substack{1\le n\le N\\ E_n>B}}
                          \log(H_n/H_{n-1}).
\]
它在所有未刷新纪录的点严格为零。特别地，取 \(f(t)=1/t\)，
\[
 \log(H_N/H_0)\le\mathcal D_B(N)+
             C'\left(1+\sum_{\substack{j\le N\\ j\in\mathcal P\cup\mathcal A}}
                       X_j^{-1}\right).                           \tag{WT3}
\]
这是对原表正谱、斜缝和既有聚点谱引理的推论，无需预设缺少严格初值。若 \(E_n\le B\) 于全尾成立，则 \(\mathcal A\) 和 \(\mathcal D_B\) 只花初段常数，恢复 [#116 S6–S7](../physical-spectra116/RECORDS.md) 的纪录代价，并同时保留 \(q\) 和 \(d\)。

## 2　给定一层，向前推一层

### 2.1　热迹割线和反向控制

暂略层号。用
\[
 \alpha=\tfrac1{31}\log[K(1)/K(32)],\quad
 h=e^\alpha A,\quad\gamma=a(S_*)-\alpha,\quad
 \delta(t)=\log h+t\gamma-\log Z(t).
\]
割线余量非负且凹，端点为零，中点为 \(J\)。故
\[
 0\le\delta(t)\le2J,\qquad
 \delta(2)=\log(X/h)=\log(1+d)-\alpha,\qquad
       \tfrac{2}{31}J\le\delta(2)\le 2J.                           \tag{WT4}
\]
下端用 \(2\) 在 \(1,33/2\) 中的比例。由 [#107 T1–T3 及其 §3](../../2026-12-14/physical-winaudit107/TWO.md) 有
\[
 \begin{split}
 X_n-h_{n-1}&\le C_0 E_n,\qquad
                  X_n-X_{n-1}\le C_0 E_n,\\
 |\log h_n-\log h_{n-1}|+|\gamma_n-16\gamma_{n-1}|
     &\le C_0(J_n+J_{n-1})\qquad (J_n\le c_0).
 \end{split}                                                       \tag{WT5}
\]
这里仅使用同体积两个端点的读数。尤其若 \(X_{j+1}\ge t-D,\ X_j\le t,\ E_{j+1}\le B\)，则
\[
 h_j\ge t-D-C_0 B,\qquad
 E_j\le 31(D+C_0B)\quad(t\ge 2(D+C_0B)>0).                         \tag{WT6}
\]
用 \(X_j\log(X_j/h_j)\le 2(X_j-h_j)\) 即得。允许 \(j\) 自己未创纪录。

### 2.2　按同一个四体积因子计算有限形状

取 \(T=E_n,\ H=X_n\)。用 \(u_n/2\) 为长度单位，记这个尺度的原表为 \(Z_-\)，即使 \(n=0\) 也只用有限的物理长度。作同一个辅助乘法
\[
 F(\mathbf v)=Z_-(\mathbf v)
       \exp[-\gamma_n\,\operatorname{vol}_4(\mathbf v)/(16\cdot1024)] .
\]
沿每轴仍为实指数正热迹，同体积比较的方向也不变。未更改任何物理压强、\(w,X,J\)。记 \([ijkl]\) 为 \(F(2^i,2^j,2^k,2^l)\) 并可随意重排。由 WT4，\(0\le H-h_n\le2T\)。特别地
\[
 \begin{split}
 [346(j+1)]&=H+O(T)\qquad(0\le j\le5),\\
 F(16s;4,8,32)&=H+O(T)\qquad(1\le s\le2).
 \end{split}                                                       \tag{WT7}
\]
第一行的括号表示一个指数，来自第 \(n\) 层 \(S_*\) 上的六个时长。第二行逐点直接用 [#107 T1](../../2026-12-14/physical-winaudit107/TWO.md)，其分母在乘因子后为 \(h_n\)，相对亏量至多 \(C J_n\)。**这里不读第 \(n-1\) 层的费用。**

第二行只需 \(s=1,3/2,2\)。按时间八的正热根 \(v_i\) 展开，这三点分别是 \(\sum v_i^2,\sum v_i^3,\sum v_i^4\)。于是 \(\sum v_i^2(v_i-1)^2=O(T)\)，各 \(v_i^4\le C(1+T)\)，因为 \(v_i\ge2\) 时单项至少 \(v_i^4/4\)。由
\[
 v^8-6v^3+5v^2=v^2(v-1)^2(v^4+2v^3+3v^2+4v+5)
\]
得到 \([2356]=\sum v_i^8=H+O(T(1+T))\)。只取 T1 的两个端点给不出这个二阶差。

给一个顶点的上界或下界标上 \(p\)，意为相应方向的偏差至多 \(C T(1+T)^{p-1}\)。常数可随有限次运算改变。以下三条规则足够。

1. 一条轴相邻三个二进点的值 \(a,b,c\) 满足 \(2a-3b+c\ge0\)。两端上界给中间上界，中间下界和一端上界给另一端下界。费用指数取输入的最大值。
2. [斜向方形比较](../../2026-12-14/physical-extremal103/README.md) 给 \([ijr(r+2)]\ge[ij(r+1)(r+1)]\)。可向右传上界，向左传下界，指数不增。
3. 若已知 \(a,c\) 上界及 \(b\) 下界，下一二进点两侧界的指数至多为输入最大值的两倍。事实上第 1 条先补齐三点。以 \(s_i\) 为第一个时长的正热根，
\[
  \sum_i s_i(s_i-1)^2(s_i+2)=2a-3b+c=O(R),\qquad
                  R=T(1+T)^{p-1}.
\]
   因为每一份都是单位副本，\(s_i\ge2\) 时 \(s_i^4\le4s_i(s_i-1)^2(s_i+2)\)，所以 \(s_i^4=O(1+R)\) 于全部根。又
\[
 \frac{s^8-7s^2+6s}{s(s-1)^2(s+2)}
     =\frac{s^5+2s^4+3s^3+4s^2+5s+6}{s+2}\le C(1+s^4)
\]
   对 \(s\ge0\) 按连续值成立。求和给 \(\sum_i s_i^8=H+O(R(1+R))\)，这不超过所述的 \(2p\) 阶误差。无需先给新空间的首指数上界。

从 WT7 在 \(0,\dots,7\) 共八个指数上做上述有限推演，一组可行上界为

| \(j\) | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| \([457(j+2)]\) 上界指数 | 8 | 2 | 2 | 4 | 8 | 16 |
| 同点下界指数 | 1 | 1 | 1 | 1 | 2 | 4 |

[check.py](check.py) 的 shape_certificate 只在这八个数字内枚举三条规则，逐行核对，并可打印证明链。这里没有将其它二进移位免费加入初值。例如 \([2356]\) 的上界指数 2 由上述非二进中点得到，由方形比较给 \([2446]\) 的上界，再用 \([2246],[2346],[2446]\) 给 \([2456]\) 的上界指数 4。随后 \([2445],[2455],[2456]\) 给 \([2457]\) 的上界指数 8。

### 2.3　收回实际读数

上表六点是 \(F_+(t)=e^{-16t\gamma_n}Z_{n+1}(t)\) 在 \(t=2^j\) 的值。记 \(R_p=T(1+T)^{p-1}\)。对 \(H\ge C_1T\)，\(F_+(1),F_+(2)\ge H-C_2'T\ge H/2\)，因为这两点的下界指数均为 1。先取 \(C_1\) 充分大，所有有限推演的常数可统一选取。因此
\[
 |X_{n+1}-H|
 \le C(R_8+R_8^2/H)\le C R_{15}.
\]
这是将 \(X_{n+1}=F_+(1)^2/F_+(2)\) 的分子分母同时与基准值比较。由 \(\log F_+\) 的凸性，
\[
 \log F_+(33/2)\ge (31/2)\log F_+(2)-(29/2)\log F_+(1).
\]
故
\[
 0\le J_{n+1}\le
 15\log\frac{F_+(1)}H+\tfrac12\log\frac{F_+(32)}H
                -\tfrac{31}2\log\frac{F_+(2)}H
       \lesssim\log(1+C R_{16}/H).
\]
末步用 \(R_{16}\ge R_8\ge T\) 及 \(-\log(1-C_2'T/H)\le 2C_2'T/H\)。
乘 \(X_{n+1}\le H+C R_{15}\)，首项用 \(\log(1+x)\le x\)，另一项在 \(T>0\) 时用 \(R_{16}/H\le(1+T)^{15}/C_1\)，合得 \(E_{n+1}\lesssim R_{16}\)。\(T=0\) 直接给精确等号。

**任意大小时的单步幂上端。** 直接沿三根空间轴用
\(\sum s_i^2\le(\sum s_i)^2\)，再将第 \(n\) 层单位下 \((4,8,16,64)\) 的最后两边按方形比较换成 \((32,32)\)，得到
\[
 Z_{n+1}(1)\le Z_n(2)^8,\qquad Z_{n+1}(2)\ge Z_n(32).
\]
故在每一层都成立
\[
 \boxed{\qquad
 X_{n+1}\le\frac{Z_n(2)^{16}}{Z_n(32)}
       =\frac{K_n(2)^{16}}{K_n(32)}
       \le\frac{K_n(1)^{30}}{K_n(2)^{15}}=X_n^{15}.
 \qquad}                                                         \tag{WT7a}
\]
末步用 \(K_n(2)^{31}\le K_n(1)^{30}K_n(32)\)。于是剩下的 \(H<C_1T\) 情形有
\[
       X_{n+1}+E_{n+1}
             \le H^{15}(1+\tfrac{15}2\log H)\lesssim R_{16}.
\]
这即证明 WT1。若只需 \(|X_{n+1}-H|\)，此处直接用 \(H+H^{15}\lesssim R_{15}\)，与前一情形合并即得首页的较低幂次。

### 2.4　允许绝对费用发散的线性版本

仍用 \(u_n/2\) 单位，记 \(a_-\) 为该单位在 \(S_*\) 上的首指数，令
\[
                 D_*=16a_- -\gamma_n\ge\alpha_n\ge0 .
\]
第一步是物理压强逐轴非增。对任意固定 \(D_0<\infty\)，
\[
 \boxed{\qquad
  D_*\le D_0\quad\Longrightarrow\quad
       |X_{n+1}-X_n|+E_{n+1}\le C(D_0) E_n .
 \qquad}                                                          \tag{WT7b}
\]
特别，若 \(n\ge1,\ J_n\le c_0,\ d_{n-1}\le D_1\)，则 WT7b 以只依赖 \(D_1\) 的常数成立。因为由 WT5
\[
 D_*\le16\alpha_{n-1}+C_0(J_{n-1}+J_n),\qquad
     2J_{n-1}\le31\alpha_{n-1}\le31\log(1+d_{n-1}).
\]
故 \(J_n\to0,\ d_n=O(1)\) 即给全尾的线性传递，容许 \(X_nJ_n\) 增长。

证明用 §2.2 同一条链。需要向长时刻外推的空间三元组只有
\[
                 235,\ 246,\ 245,\ 345,\ 346,\ 356,\ 456,\ 457 .
\]
[check.py](check.py) 逐项核实这些数字。它们逐边支配 \(235\)，故在任一这种空间 \(S\) 上，修正后首指数至多
\[
     \frac{\operatorname{vol}(S)}{1024}(a_- -\gamma_n/16)
             \le C D_0 .
\]
两种多项式外推中的根均有固定上端，全部偏差因而都是 \(O_{D_0}(E_n)\)。又 \(2J_n\le31D_0,\ h_n\ge e^{-2J_n}X_n\)，按 #107 T1 的两个端点比较，有
\[
    F_+(1)\ge h_n e^{-\delta_n(16)},\qquad F_+(2)\ge h_n .
\]
于是两点都有 \(c(D_0) H\) 下端及 \(C(D_0)H\) 上端。直接比较 \(F_+(1)^2/F_+(2)\) 与 \(H\)，再用 §2.3 对数外推式，得 \(J_{n+1}\lesssim_{D_0}E_n/H\)。这证明 WT7b。

### 2.5　留一份半尺度的真空

有不需要任何费用上端的单层压强控制
\[
 \boxed{\qquad
  \max\{\tfrac{175}{81}a_n(S_*),\tfrac{175}{16}a_-\}
       +\alpha_n\le D_*\le \log(1+C\sqrt{E_n}).
 \qquad}                                                         \tag{WT7c}
\]
确实，按半尺度为单位，记 \(P_0=P(\infty,4,8,32)\)。在
\(P(\infty,8,16,64)\) 从短到长放开三根有限边，每次在 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 用短端 4。每步换入短端的压强分别为
\(P(\infty,4,16,64),P(\infty,\infty,4,64),P(\infty,\infty,\infty,4)\)，都至多为 \(P_0\)。因此
\[
 P(\infty,8,16,64)\le
  [(4/8)^2+(4/16)^2+(4/64)^2]P_0=(81/256)P_0 ,
 \qquad a_n(S_*)\le(81/16)a_- .
\]
这给左侧。WT7 中时间八的半尺度真空为
\(v=\exp(8a_- -\gamma_n/2)=\exp(D_*/2)\ge1\)。
只保留这一份副本，已有
\[
 (e^{D_*}-1)^2=(v^2-1)^2\le4v^2(v-1)^2\lesssim E_n .
\]
此处的 \(a_-\) 是原表压强，在证明中可以反向读出其上界。

### 2.6　利用压强再降低单步幂次

若同样采用 P3，则 WT7a 可加强为
\[
 \boxed{\qquad X_{n+1}\le h_n^{277/32}\le X_n^{277/32} .\qquad}   \tag{WT7d}
\]
回到 \(u_n\) 单位，令 \(Q(t)=1024\,u_n^4P(\infty,t,4,8)\)，仍省略有限边的单位。于是
\(Q(\infty)\le a_n(S_*),\ Q(1)\le\log Z_n(1)=a_n(S_*)+\log A_n\)。
P3 给 \(Q(2)\le Q(1)/4+3Q(\infty)/4\)，故 \(Q(2)-a_n(S_*)\le(\log A_n)/4\)。

在时长 2 依次将三根空间边 \(4,8,32\) 伸至 \(8,16,64\)，每步的其余三边排序后逐轴支配 \((2,4,8)\)，对数迹的导数由相应首指数上控。新增四体积为 \(14\cdot1024\)，故
\[
 \log Z_{n+1}(1)\le\log Z_n(2)+14Q(2).
\]
分母仍用 WT7a 的 \(Z_{n+1}(2)\ge Z_n(32)\)。写 \(L=\log h_n\)，有
\[
 \begin{split}
 \log X_{n+1}
 &\le 2\log K_n(2)+7\log A_n-\log K_n(32)\\
 &=8 L+21\alpha_n-2\delta_n(2)\le(8+21/32)L .
 \end{split}
\]
最后用 \(K_n(32)\ge1\)，即 \(32\alpha_n\le L\)。在 \(E_n\) 有界的部分，WT1 对增量更强。WT7d 可在 \(E_n\) 任意大时使用。

## 3　有限段内的固定阈值

### 3.1　任一低费用层的首指数

略层号。在 \(J\le1/4\) 时有
\[
 a(S_*)\le \tfrac{128}{47}\alpha+C(1+\sqrt A)J .
                                                                    \tag{WT8}
\]
这一步不用上一层。用 [#103 (9)–(12)](../../2026-12-14/physical-affinex103/FLAT.md)
和 [#116 W8](../physical-weak116/README.md) 的共同记号，记
\[
 g(x)=256x\,u_n^4[P(\infty,x,8,32)-P(\infty,\infty,8,32)],
\]
有限边省略单位。按上述两处，\(g(4)\ge 47a(S_*)/64,\ 4g(2)\le 2g(4)+\log A\)，且 \(xg(x)\) 非增。
令 \(v_i=e^{\alpha-w_i}\)。由 [#103 ANGLE (6)](../../2026-12-14/physical-affinex103/ANGLE.md)，
\[
 \sum v_i=h,\quad
 \sum v_i(1-v_i)^2\le 2h(1-e^{-J}),\quad
 \sum_{v_i\le1/2}v_i\le8hJ,\quad
 \#\{v_i>1/2\}=h+O(hJ).
\]
末项用 \(\sum (2v_i-v_i^2)=h+O(hJ)\) 和 \(2v-v^2=1-(1-v)^2\)。

从 4 伸至 6，取左端 2。按 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md)，新空间同序号有
\(w_i'\ge w_i/2-g(2)/2-g(4)/2+g(6)\)。
换轴给
\[
 K(6)=e^{-6g(4)+4g(6)}\sum_i e^{-4w'_i}.
\]
对 \(v_i>1/2\) 的项用 \(w'_i\ge0\)，因 \(6g(4)-4g(6)\ge 3g(4)\)，共至多 \(e^{-3g(4)}h(1+CJ)\)。其余至多
\[
 e^{2g(2)-4g(4)-2\alpha}\sum_{v_i\le1/2}v_i^2
                      \le C e^{-3g(4)}\sqrt A\,hJ .
\]
而 \(K(6)\ge h e^{-6\alpha}(1-2J)\)，取对数得 WT8。

**固定费用下的纯乘性界。** WT7c 给 \(16a_-\le(256/175)\log(1+C\sqrt E)\)。又 \(g(2)\le8a_-\) 由 #103 (11) 得到。所以上述其余项的上界中可以把 \(\sqrt A\) 换成 \(e^{16a_-}\)，得到
\[
 a(S_*)\le \tfrac{128}{47}\alpha+
        C(1+\sqrt E)^{256/175}J\qquad(J\le1/4).
\]
每个 \(E\le B\) 的层都有 \(\alpha,d,a(S_*),|\gamma|=O_B(1)\)，用 WT4、WT7c 和 \(2J\le31\alpha\)。在 \(J>1/4\) 时 \(\alpha>1/62\)，因此两种大小都给出
\[
 \boxed{\qquad
 E_j\le B\quad\Longrightarrow\quad
 q_{j+5}\le b_{j+5}\le1024a_j(S_*)
       \le C_B\alpha_j\le C_B\log(1+d_j).
 \qquad}                                                         \tag{WT8a}
\]
换形见 [#116 S5](../physical-spectra116/RECORDS.md)。这一式在热秩有界的部分同样成立。给定固定费用上端后，不用另收相邻层的压强。

**高秩层的单侧斜率和后续费用。** 只假设 \(E_n\le B\)，写 \(X=X_n\)。当 \(X\) 很大时，有
\[
 \boxed{\qquad
  \gamma_n\le C_B(\log X)^{-1/2},\qquad
  \frac{q_{n+5}}{1024}\le a_n(S_*)
         \le\log(1+d_n)+C_B(\log X)^{-1/2}.
 \qquad}                                                         \tag{WT8b}
\]
另一侧若 \(\gamma_n\le-\epsilon\)，其中 \(\epsilon>0\) 固定，则在
\(k=\log_{16}\log X+O_B(1)\) 有
\[
 \boxed{\qquad
 E_{n+k}\ge X^{c_{B,\epsilon}},\qquad
 \max_{0\le j\le k}|X_{n+j}-X|\le X^{1/3},\qquad c_{B,\epsilon}>0 .
 \qquad}                                                         \tag{WT8c}
\]
还可将 \(1/3\) 换成任意固定正数，改动常数即可。

的确 WT1 给 \(1+E_{m+1}\le C'(1+E_m)^{16}\)，故
\[
  \log(1+E_{n+j})\le D_B16^j,\qquad
  D_B=1+\log(1+B)+(\log C')/15
\]
（增大 \(C'\ge1\)）。取 \(k=\lfloor\log_{16}[(\log X)/(4D_B)]\rfloor\)。对 \(0\le j\le k\)，\(E_{n+j}\le X^{1/4}\)，且 WT1 的同一递推上端也控制 \(|X_{n+j}-X_{n+j-1}|\)（\(j\ge1\)），累加给 \(kX^{1/4}\le X^{1/3}\)。于是 \(J_{n+j}\le 2X^{-3/4}\)。由 WT5
\[
       |\gamma_n-16^{-j}\gamma_{n+j}|\le C X^{-3/4}.
\]
在 \(j=k\) 用 \( \gamma_{n+k}\le a_{n+k}(S_*)\le (81/64)4^k a_n(S_*)\)，即 WT7c 的三根轴证明中把倍率 2 换成 \(2^k\)。再用 WT7c 的 \(a_n(S_*)=O_B(1)\) 即得 WT8b。若 \(\gamma_n\le-\epsilon\)，则
\(\alpha_{n+j}\ge(\epsilon/2)16^j\) 于所有这些 \(j\) 成立，所以由 ANGLE (7)
\[
        2E_{n+j}\ge\big(e^{(31\epsilon/4)16^j}-1\big)^2 .
\]
取 \(j=k\) 即得 WT8c。若改变 \(1/3\)，相应减小上文的 \(1/4\)。例如在全尾 \(E_m=X_m^{o(1)}\) 的上端下，每个高秩且 \(E_n\le B\) 的子列就有
\(a_n(S_*)-\log(1+d_n)\to0\)，用 WT4 收尾。这里上端可写成 \(1+E_m\le C_\sigma X_m^\sigma\) 对每个 \(\sigma>0\) 成立。

### 3.2　局部命题

给定 \(B\ge1\)，有 \(e>0,\ L\in\mathbb N_{>0},\ r=L+5,\ D,R<\infty,\ \eta>0\)。在原 \(S_*\) 上数
\(V_i=\#\{k:w_{ik}(S_*)<e\}\)。则
\[
 \boxed{\quad
 i\ge r,\quad X_i\ge R,\quad \max_{|s-i|\le r}E_s\le B,\quad
 q_{i-L}<\eta
 \quad\Longrightarrow\quad
 V_i\le V_{i-1},\qquad |V_i-X_i|\le D .\quad}                       \tag{WT9}
\]
阈值对所有符合条件的中心相同。窗外任意大的 \(E_s\) 不参加这个命题。

**实现列。** 先取所有 \(L\to\infty\) 及相应中心 \(i=i(L)\)，满足左侧条件，其中暂取
\(R=L^2,\ \eta=16^{-2L}\)。允许只取部分 \(L\)。WT1 和 WT4 给
\[
 |X_{m+1}-X_m|=O_B(1),\quad |X_m-h_m|\le2B,\quad X_m\asymp X_i
                          \qquad (i-L\le m\le i+L).
\]
又有 \(b_{i-L}\le1024a_{i-L-5}(S_*)=O_B(1)\)。用
[#108 P2](../../2026-12-14/physical-windcheck108/PRESSURE.md)，对每个固定整数 \(s\)，
\[
 b_{i+s}\le4^{-(L+s)} b_{i-L}
            +3(1+4^{L+s})q_{i-L}\longrightarrow0 .
\]
因此每个固定层移和正紧空间盒上的普通首指数一致趋零，只须用更早一个固定层的立方作上界。固定比换轴后的斜首指数同样有趋零上端。

**同时消去一个体积项。** 仅知 \(\gamma_i\to0\) 不足以消去 \(h_i\gamma_i\)。
取
\[
 \beta=16^{-L}\gamma_{i+L},\qquad
 \widehat Z_s(\mathbf v)=
 Z_{i+s}(\mathbf v)\exp[-16^s\beta\,\operatorname{vol}_4(\mathbf v)/1024].
\]
\(\beta\to0\)，且对 \(|s|\le L\) 有
\[
 |\gamma_{i+s}-16^s\beta|\le C_B/X_i,\qquad
 \widehat Z_s(t;S_*)=h_{i+s}+O_B(1)\qquad(1\le t\le32).             \tag{WT10}
\]
第一式在 WT5 反向迭代，用几何权求和，第二式用 WT4。始终有
\(\widehat Z_s(\mathbf v)=\widehat Z_0(2^s\mathbf v)\)。
对所有扭缝、斜切也乘同一个四体积因子。这里只是计算余量，同体积恒等式与不等式保持，时间轴和旁观轴上的正指数和保持，全部 \(w\)、整数标记、单位重数和有序编号保持。压强比较、横向 R2 仍在原表上作。

**带标记聚点所需的界。** 以下逐项说明 [#116 R19 后的核查](../physical-pos116/README.md) 可用于这样的列。

1. 对任意固定整数 \(s\) 及正紧盒 \(I\)，有
\[
 |\widehat Z_s(t;S)-h_{i+s}|
   +\sum_k\widehat\lambda_k^2 e^{t\widehat\lambda_k}
   +\sum_{\mathbf m_k\ne0}e^{-tw_k}\le C_{B,I},\qquad
 \widehat\lambda_k=a_{i+s}(S)-w_k-16^s\beta\,\operatorname{vol}(S)/1024 .
\]
   常数不随固定层移 \(s\) 变，开始适用的列号可以随它变。首项正是 [#106 §2 的 56 个归一形状](../../2026-12-14/physical-additive106/README.md) 的三条规则。WT10 已给该处初值，每一有限链用有限多个额外固定层移，\(h_{i+s'}-h_{i+s}=O_B(|s'-s|+1)\)。其余两项由中心二阶差及 [T10](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 得到。对 T10 的比
   \(1-Z(3t/2)^2/(Z(t)Z(2t))\) 乘体积因子前后完全相同。
2. 对各固定原轴和所需辅助斜轴，修正给首指数加 \(o(1)\)。对于斜普通表，两个固定正时间上的余量上端及下端由 #110 K3 的整数比节点和凸性给出，首指数同时不小于两点对数割线斜率，故也趋零。在一切固定正能窗上取限，修正的 \(-\widehat\lambda_k\) 与原 \(w_k\) 有相同极限。原指数二阶和取限时**用修正后的二阶和**，包括可能出现的零点原子，不展开成原和与 \(h_i\beta\) 的差。极限二阶导数非负完全单调，因为修正首指数有趋零上端。[#108 §2](../../2026-12-14/physical-cusp108/README.md) 的逐轴二次上端由此成立，短时幂界只需先在每个固定层移取限。真缝亏量在固定几何上只乘趋一的因子。[斜切](../../2026-12-14/physical-double109/README.md) 和 [K7、K42](../physical-cone110/README.md) 使用的等体积恒等式、固定几何的非零标记热和及原谱根比较均保留。
3. 将上述列的全部带标记聚点连同固定整数层移一同收入，并取对角闭包。每张这样的表仍可由有限表实现。按可数读数及精度选对角列，在第 \(j\) 步同时保证各 \(|s|\le j\) 的 \(b\) 及体积修正趋零，所需稍宽紧盒的上端来自第 1 项。逐轴凸性恢复实紧盒，真标记用 K42 及半时间热和截尾。由此在整个族中可取移位、再取聚点，常数保持。无需保证移位后的中心还满足原来同一个 \(q\) 门槛。[#114 E1](../physical-energy114/README.md) 在每张极限表上应用，[C34](../physical-cusp114/README.md) §12 的再取聚点论证适用此族。
4. [#115 Y3–Y9](../physical-shape115/README.md) 的热步长、横向左端、形变终点先固定。修正因子在所变轴上为指数线性函数。实支和相应复根乘回同一整函数，角度比较仍先用原 R1，新增修正角在每个固定复紧集趋零。消常数的幂和用 \(\widehat Z-h\) 直接作差分，故 [YA4–YA6](../physical-yaudit115/README.md) 的复窗计数及短时幂界照用。于是由 [#115 CLOSE §§2–3](../physical-scaling115/CLOSE.md) 的 L2–L5，存在整个族共用的 \(\varepsilon_0>0\)，在 \(S_*\) 依次加倍三根空间边的三种实际配对上均有
\[
        0<\mathcal E\le\varepsilon_0
           \quad\Longrightarrow\quad \mathcal E'\ge3\mathcal E/2. \tag{WT11}
\]
   这里 \(\mathcal E,\mathcal E'\) 是配对的正极限能量。各起始边长作一次固定的单位换算就回到 L2 的 \(x=1\)，所用旁观边只有有限多对。没有交换物理层极限与长轴或短时极限。

**回到原计数。** 若实现列族为空，则充分大的 \(L\) 已满足 WT9。否则先固定足够小的 \(e>0\)，使 \(4e\le\varepsilon_0\)。若 \(V_i>V_{i-1}\) 无限次，在第 \(i-1\) 层取总有序编号 \(k=V_{i-1}+1\)，它在 \(S_*\) 的能量至少 \(e\)，在 \(2S_*\) 上的能量小于 \(e/2\)。按 [PA2–PA4](../physical-paudit115/README.md) 及 [YA1](../physical-yaudit115/README.md)，R2 先取固定左端，四端共同取限，再放左端到零。得到同一张表上的实际配对，
\[
   e/2^j\le\mathcal E_j\le 2^{2-j}e,\qquad
   \mathcal E_j/2\le\mathcal E_{j+1}\le2\mathcal E_j\qquad(0\le j<3),
   \qquad\mathcal E_3\le e/2 .
\]
WT11 与此矛盾。

最后 \(\alpha_i=a_i(S_*)-\gamma_i\to0\)。§3.1 中 \(w\ge e\) 的部分满足 \(v\le e^{-e/2}\)，总 \(v\) 至多 \(C_e B\)。在 \(w<e\) 上有 \(v\ge e^{-e}\)，故 \(\sum_{w<e}(1-v)^2\le C_e B\)。用 \(\sum(2v-v^2)=h_i+O(B)\) 即得 \(|V_i-X_i|\le D\)，其中 \(D\) 仅依赖 \(e,B\)。若 WT9 对这些 \(e,D\) 和所有充分大的 \(L\) 仍有反例，即可按前述 \(R,\eta\) 选出反例实现列，矛盾。

## 4　只给实际越过的区间分配读数

给定 \(B\)，用 WT9 的常数。取 \(R_0>2D+C_0 B+2\)。只考虑 \(E_n\le B,\ H_n>H_{n-1}\) 的层，写 \(t=H_n=X_n\)。略去所有 \(t\) 低于某个固定上端的区间，其总长有界。另略去最后 \(r\) 层，它们中合格的各段长度至多 \(C_0 B\)，因为 WT5。

令 \(u-1\) 为 \(n\) 之前最后一个满足 \(X_{u-1}<t-R_0\) 的位置。对充分大的 \(t\) 它存在且 \(u>r\)，因为最初 \(r+1\) 个读数固定。于是
\[
           t-R_0\le X_i\le t\qquad (u\le i\le n).
\]
以下三种情形覆盖全部保留的区间。

1. 若在 \([u-r,n]\) 存在 \(E_j>B\)，取最后一个。它有 \(E_{j+1}\le B\)。由 WT5 从 \(u\) 往回，或直接用上式，得 \(X_{j+1}\ge t-R_0-r C_0 B\)。WT6 给
\[
        X_j\ge t-R_0-(r+1)C_0 B,\qquad B<E_j\le31[R_0+(r+1)C_0 B].
\]
   且 \(H_j\le t\)。故 \(j\) 可收入 \(\mathcal A\)。
2. 若上段全为 \(E\le B\)，但在 \((n,n+r]\) 有 \(E_j>B\)，取第一个。每一步的上一层都有 \(E\le B\)，含进入 \(j\) 的最后一步。由 WT1，记 \(F_B=CB(1+B)^{15}\)，得
\[
     B<E_j\le F_B,\qquad |X_j-t|\le r F_B,\qquad H_j\le t+r F_B .
\]
   仍可收入 \(\mathcal A\)，有 \(E_{j-1}\le B\)。这正是把超门槛读数的上端限制到**固定有限数**需要 WT1 的地方。
3. 剩下的情形在 \([u-r,n+r]\) 都有 \(E\le B\)。若每个 \(u\le i\le n\) 均满足 \(q_{i-L}<\eta\)，由 WT9 得
\[
          t-D\le V_n\le V_u\le X_u+D<t-R_0+C_0B+D ,
\]
   与 \(R_0\) 的选择矛盾。故有 \(i\) 使 \(q_{i-L}\ge\eta\)。取 \(j=i-L-5\)，由 WT5 有
   \(t-R_0-r C_0B\le X_j\le H_j\le t\)，且 \(E_j\le B\)。§3.1 给 \(d_j\ge c>0\)，减小 \(c\) 使 \(c\le\eta\)，故 \(j\in\mathcal P,\ j+5\le n\)。

相应地取统一的 \(K,C\)。每段 \([H_{n-1},H_n]\) 都在所选 \(j\) 的
\([X_j-C,X_j+C]\) 内。全部区间的内部互不相交，故同一个 \(j\) 被用到任意多次，所支付的总长也至多 \(2C\)。这证明 WT2，常数可向上合并。在给定区间 \(I\subset[1,\infty)\) 内，同样得到
\[
 \sum_{\substack{1\le n\le N\\ E_n\le B}}
     |I\cap[H_{n-1},H_n]|
 \ \le C+C\#\{j\le N:j\in\mathcal P\cup\mathcal A,\
                         \operatorname{dist}(X_j,I)\le C\}.       \tag{WT12}
\]
例如 \(I=[M,2M]\)，若超门槛的刷新只越过该区间的 \(1-\theta\) 以下，且整个区间已越过，则至少有 \(c_\theta M\) 个不同读数。若其中 \(\mathcal A\) 仅 \(o(M)\) 个，这些读数就可全部要求 \(q_{j+5},d_j\) 同时达到固定正常数。这里 \(M\) 充分大，\(\theta>0\) 固定。

## 5　无需全尾上界的检验

令 \(g,\psi:[1,\infty)\to[1,\infty)\) 各自趋于无穷，允许任意慢。记
\[
 \begin{split}
 \mathcal R_g&=\{j:H_j-X_j\le g(X_j)\},\\
 \mathcal A^*_N&=\{0\le j\le N:j\in\mathcal R_g,\ B<E_j\le\psi(X_j),\
        \exists k\in[0,N],\ |k-j|=1,\ E_k\le B\},\\
 \Xi_B(N)&=\mathcal D_B(N)+\sum_{j\in\mathcal A^*_N}1/X_j .
 \end{split}
\]
若 \(H_N\to\infty\)，WT3 可将 \(\mathcal A\) 换为 \(\mathcal A^*_N\)，将 \(\mathcal P\) 中 \(\mathcal R\) 换为 \(\mathcal R_g\)，只增加固定初段常数。因为 \(\mathcal R\) 上 \(X_j\ge H_j-C\) 随 \(j\) 趋于无穷。若 \(H_N\) 有界，整个左端由常数支付。故这些替代持续有效，无需预先知道 \(C,K\)。

**无严格初值的代价。** 令 \(D_j^{\rm abs}=A_j-K_j(2)\)。由 [#116 W5 第二行](../physical-weak116/README.md) 及其所用的 [#89 联合有理缝](../../2026-12-13/physical-seed89/LINEAR.md)，若无严格初值则每层
\[
 d_j\ge D_j^{\rm abs}/A_j>2^{-69}A_j^{-3}
                         \ge 2^{-69} X_j^{-3},\qquad p_{j1}\ge1/X_j .
\]
只用 W5 第一行则把下文的 3 改为 9 并改常数。任给 \(\nu>0\)，WT3 因此给
\[
 1+\Xi_B(N)+\sum_{j\le N} p_{j1}d_j^\nu
 \ \gtrsim_{B,\nu}\ 
     \log H_N+\sum_{j\le N}X_j^{-1-3\nu}
 \ \ge\ \log H_N+\frac{N+1}{H_N^{1+3\nu}} .                       \tag{WT13}
\]
两份下端取最大再除二。常数也允许依赖表及 \(g,\psi\)。

给定 \(\epsilon,\theta>0\)，将首根读数限于
\[
 \mathcal I=\{j:j\in\mathcal R_g,\ E_j\le B\}
                  \ \cup\ \{j:X_j\le(1+j)^\theta\}.
\]
下式对两种 \(F_j=d_j^\nu\) 或 \(F_j={\bf1}_{d_j\ge(1+j)^{-\epsilon}}\) 都成立，
\[
 \boxed{\quad
 \liminf_{N\to\infty}\frac{\Xi_B(N)+
                \sum_{j\le N,\ j\in\mathcal I}p_{j1} F_j}
                        {\log(2+N)}>0 .
 \quad}                                                           \tag{WT14}
\]
取 \(0<\lambda<\min(\theta,1/(1+3\nu),\epsilon/3)\)。若 \(H_N\ge N^\lambda\)，用 WT3，固定正 \(d\) 最终都超过阈值。否则后半段全部通过低秩筛选及偏差阈值，首根权乘偏差幂的和至少 \(cN^{1-(1+3\nu)\lambda}\)，指示版至少 \(cN^{1-\lambda}\)。

**温和上端的两种用法。**

* 在任何所选无穷前缀列上，若有某个固定 \(B\) 和 \(0<\delta<1\) 满足
\[
 \mathcal D_B(N)\le(1-\delta)\log H_N+O(1),\qquad
 \sum_{j\in\mathcal A^*_N}X_j^{-1}=o(\log H_N)                     \tag{WT15}
\]
  于 \(H_N\to\infty\) 时，则在这条列的 WT14 中可**整项删去** \(\Xi_B\)。第一式只限制超门槛刷新占全部对数增量的比例。第二式只读一个可任意缓慢增宽的有限区间，且只读紧邻 \(E\le B\) 的点。证明在 WT3 把 \(\mathcal D_B\) 移到左端，再吸收第二项。若 \(H_N\) 有界，无须 WT15。
* 特别地，只要求 \(E_j\) 在 \(\mathcal R_g\) 的高秩部分有界即可取足够大的 \(B\) 使 WT15 成立。离开这一部分，费用无须任何逐层上端。对有界 \(H_N\) 则由 \(2J_j\le\log A_j\) 直接得到全部费用有界。

由逆否，WT14 左侧为零即可接通严格有限初值及 [BRIDGE](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 的指定支撑相共同正隙。若同时采用 WT15，可以只看正偏差的部分。在 WT15 下，即使没有考察严格初值，只要 \(H_N\) 无界，由 WT3 就必须有
\[
 \sum_{\substack{j\le N,\ j\in\mathcal R_g,\ E_j\le B\\
                  q_{j+5},d_j\ge c,\ j+5\le N}} X_j^{-1}
                                    \ \gtrsim\ \log H_N .          \tag{WT16}
\]
因此在这组位置的所有高秩列上 \(d_j=o(1)\) 或 \(q_{j+5}=o(1)\) 都足以排除无界热秩。这里要求小量时用未加 \(q,d\) 下限的集合。

### 5.1　单个尾部和与稀疏检查

可以只给一个尾部条件。取 \(0<\tau<1/(2C_0)\)。在所选前缀列上，对某个固定 \(B\ge1\) 有
\[
 \sum_{\substack{j\le N,\ j\in\mathcal R_g\\ E_j>B}}
     \left[J_j+{\bf1}_{J_j>\tau}\log(1+E_j)\right]
                                   =o(\log H_N)                    \tag{WT16a}
\]
即可推出 WT15。确实 \(\mathcal A^*_N\) 的每项 \(1/X_j\le J_j/B\)。又凡刷新纪录，\(j\in\mathcal R_g\)。若 \(J_j\le\tau\)，WT5 给
\(\log(H_j/H_{j-1})\le-\log(1-C_0J_j)\le2C_0J_j\)。
否则 \(\log(H_j/H_{j-1})\le\log X_j\le\log(E_j/\tau)\)。
若右端只假设为 \(o(\log N)\)，在 WT14 除以 \(\log N\) 后同样可删去 \(\Xi_B\)。特别在 \(J_j\to0\) 的分支只需尾部 \(J_j\) 的和。即使 \(E_j\) 在某些纪录位置上无界，WT16a 也未逐个限制它们。

另一种做法是只查一条间隔有界的预定层列 \(\mathcal S\)。设充分晚时每个 \(j\) 前有 \(s\in\mathcal S\cap[j-m,j]\)，\(m\) 固定。令 \(\rho=277/32\)，也可只用 WT7a 取 \(\rho=15\)。给任意 \(p>\rho^m\)。只要求
\[
 \sup\{E_s:s\in\mathcal S,\ H_s\le X_s^p\}<\infty                 \tag{WT16b}
\]
即可保证某个 \(B\) 使 WT3 中 \(\mathcal D_B\) 有界、\(\mathcal A\) 的和有界。实际上若 \(H_j=X_j+O(1)\to\infty\)，则由 WT7d 或 WT7a
\[
   X_s\ge X_j^{\rho^{-m}},\qquad H_s\le H_j\le X_j+O(1)\le X_s^p
\]
最终成立。WT1 迭代至多 \(m\) 次，得到 \(E_j\le B\)，这个 \(B\) 和允许的固定纪录距离无关，起用层号可以依赖距离。先定此 \(B\)，再用 WT2 得到具体距离，故没有循环依赖。此时 WT21 也成立。若希望将 WT16b 的 \(\mathcal S\) 上端写成 #116 S1 的 \(X_s\sum_i p_{si}z_{si}^2\) 上端，逐层两向比较即够用。

## 6　正偏差层的长圆费用

略层号。这里全程只假设**被测这一层** \(E\le B\)。置
\[
 y_i=Xp_i,\quad Y=\max y_i=1+d,\quad M_v=\sum_i y_i^v .
\]
有 \(M_1=M_2=X,\ \mathbb E_p y=1,\ Y\le C_B\) 和
\(V=\sum y_i(y_i-1)^2\le C_B\)。最后一式是 [#116 S1 的逐层比较](../physical-spectra116/RECORDS.md)。真正用到的条件也可直接写成 \(V\le B'\)。按 [#116 R27](../physical-pos116/README.md)，
\[
       2J(T)=\log\frac{X M_T}{M_{(T+1)/2}^2}.
\]
有以下两种尺度的估计。

1. 对 \(T\ge3\) 有
\[
 \log(1+XJ(T))=\min\{T\log(1+d),\,\log X\}+O_B(1+\log T).
                                                                    \tag{WT17}
\]
   此处读取本层首热概率，未在未知后尾把斜率换成物理压强。
2. 若同时 \(d\ge c>0,\ X\ge2\)，写
\[
                  Q(T)=\min\{\log(1+Y^T/X),\,\log X\}.
\]
   对一切实 \(T\ge3\) 同时有
\[
 \boxed{\qquad
       2J(T)=Q(T)+O_{B,c}(1),\qquad
          J(T)\asymp_{B,c} Q(T).
 \qquad}                                                          \tag{WT18}
\]
   小 \(Y^T/X\) 时第二式保留相对量级，大时第一式保留对数系数。特别是 \(T\log Y=2\log X+O(1)\) 已有 \(2J(T)=\log X+O_{B,c}(1)\)。

**证明。** 对 \(v\ge2\) 有 \(M_v\ge\max(X,Y^v)\)，分别用 \(p\) 下的 Jensen 和保留一份首根。对 \(v\ge3\)，将 \(y^{v-1}\) 于一作二阶估计，线性项按 \(p\) 抵消，给
\[
        M_v\le X+C_B v^2 Y^v .
\]
故 \(2XJ(T)\le C_B T^2Y^T\)，又 \(2J(T)\le\log X\)。若 \(T\log Y\ge\log X\)，用 \(\log X\le C_B T\)。这给 WT17 的上端。

令 \(\ell=(T-1)/2\ge1\)。有
\[
 1-e^{-2J(T)}
          =\frac{\operatorname{Var}_p(y^\ell)}{\mathbb E_p y^{2\ell}},
 \qquad \mathbb E_p y^\ell\le Y^{\ell-1}.
\]
方差只留一份首根，得
\[
       2J(T)\ge \frac{d^2Y^{T-2}}{M_T}.
\]
在 \(d\ge1/T\) 时有 \(XJ(T)\gtrsim_B T^{-4}\min(Y^T,X)\)。否则 \(T\log Y\le1\)。这就证明 WT17。

若 \(d\ge c\)，可改进为
\[
          \max(X,Y^v)\le M_v\le X+C_{B,c}Y^v\qquad(v\ge2).
\]
确实在 \(y\ge1+c/2\) 只有 \(O_{B,c}(1)\) 份副本，\(y^{v-1}\) 扣去一和线性项后的贡献乘 \(y\) 至多 \(C_c Y^v\) 每份。在 \(0\le y\le1/2\)，余项至多 \(C v(y-1)^2\)，在 \(1/2\le y\le1+c/2\) 至多 \(C v^2(1+c/2)^v(y-1)^2\)。两部分乘 \(y\) 后由 \(V\) 求和，且 \(v^2(1+c/2)^v\le C_cY^v\)。

设 \(z=Y^T/X\)。代入对数式给
\[
     2J(T)=\log(1+z)-2\log(1+\sqrt{Y z/X})+O_{B,c}(1)
           =Q(T)+O_{B,c}(1).
\]
末步分别在 \(z\le X\) 和 \(z>X\) 比较。另由方差下端及 \(M_{(T+1)/2}\ge X\)，
\[
      c_{B,c}\min(z,1)\le 2J(T)\le\log(1+C_{B,c}z).
\]
这在 \(Q(T)\) 有界时给相对量级，\(Q(T)\) 大时用加性误差，即得 WT18。

**只测接近纪录处的长圆。** 在 WT15 下，若 \(H_N\to\infty\)，对任意指定的 \(T_j\ge3\)，WT16 与 WT18 给
\[
 \sum_{\substack{j\le N,\ j\in\mathcal R_g\\E_j\le B,\ X_j\ge 2}}
 \frac{\log(1+X_jJ_j(T_j))}
      {X_j\min(T_j,\log X_j)}
                       \ \gtrsim\ \log H_N .
                                                                    \tag{WT19}
\]
确实当 \(Y\ge1+c,\ X\) 充分大时，\(Y^T\le X\) 给 \(XJ(T)\gtrsim Y^T\)，另一段 \(Y^T\ge X\) 给 \(XJ(T)\gtrsim X\)。固定低秩部分在 WT16 至多花初段常数，因为那里的原证只需 \(H_j-X_j\le C\)。若 \(T_j\to\infty\) 于上述高秩部分，且费用对 \(\min(T_j,\log X_j)\) 仅有次指数增长，则已排除 \(H_N\to\infty\)。也可直接要求 WT19 的左侧沿所选前缀列为 \(o(\log H_N)\)。此结论只给热秩有界。此时再有 \(\liminf d_j=0\) 则可用 W5，或直接用 WT14 的检验。

### 6.1　同一长圆在所有高纪录附近的总费用

上述论证还给出一个**共同长度、全前缀累计**的版本，避免在每层分别选 \(T_j\)。沿 WT15 的前缀列，设 \(H=H_N\to\infty\)。取任意 \(0<a<\delta\)，记 \(M=H^a,\ W=(1+c)^T\)，其中 \(c>0\) 为 WT2 的固定下端。有
\[
 \boxed{\quad
 \sum_{\substack{j\le N,\ j\in\mathcal R_g,\ X_j\ge M\\ E_j\le B}}
           J_j(T)
    \ \gtrsim_{B,a,\delta}\
      M\min\{\log(1+W/M),\,\log M\}\log H
           \qquad(T\ge3).
 \quad}                                                           \tag{WT20}
\]
隐常数还可依赖表，**与 \(T,N\) 无关**。左侧甚至可限在 WT16 指定的正读数上。

只对 WT2 证明中的各段与 \([2M,H]\) 的交集积 \(1/t\)。超门槛刷新总共至多花 \((1-\delta)\log H+O(1)\)，所以留下
\((\delta-a)\log H-O(1)\)。每个证据点 \(X_j\ge 2M-C\ge M\)。按 WT15 吸收 \(\mathcal A^*_N\) 的费用，即 WT16 在 \(X_j\ge M\) 的部分仍成立。由 WT18 和 \(x\log(1+W/x),\ x\log x\) 在 \(x\ge1\) 上非减，
\[
 X_jJ_j(T)\gtrsim
     M\min\{\log(1+W/M),\log M\} .
\]
乘 \(1/X_j\) 求和即得。因而先固定 \(T\)，再送 \(H\) 到无穷，除以 \(\log H\) 后的下极限至少 \(c_1(1+c)^T\)。也可同时取 \(T\) 使 \(W\ge M^2\)，此时下端为 \(c_2 H^a(\log H)^2\)。

若 \(E_j\le B\) 于所有充分高的 \(\mathcal R_g\) 点成立，包括 #116 S1，则有更强的
\[
 \sum_{\substack{j\le N,\ j\in\mathcal R_g,\ E_j\le B\\
                   q_{j+5},d_j\ge c,\ j+5\le N}}
               J_j(T)
 \ \gtrsim\
 H\min\{\log(1+W/H),\log H\}
             +W\max\{0,\log(H/W)\}.                               \tag{WT21}
\]
确实在每个已走完的充分高的 \([R,2R]\) 上，WT12 至少给 \(c_3 R\) 个不同的正读数，\(R-C\le X_j\le 2R+C\)。取 \(R=H/2,H/4,\ldots\)，每份读数只重叠有界次。首段给第一项。\(R\ge W\) 的每段由 WT18 给至少 \(c_4 W\)。当 \(W\) 小于所取固定初段时，漏掉的层数有统一上端，当 \(H/W\) 有界且 \(H\ge W\) 时首段已足够。两项取最大即证。

所以在 S1 和 \(H\to\infty\) 下，所有**固定** \(T\) 的逐层 \(X_jJ_j(T)\) 上端确实自动有限，见 WT17。然而高纪录附近的 \(\sum J_j(T)/\log H\) 的下极限亦被迫至少按固定正指数增长。若 \(W\ge H^2\)，这些层合计至少 \(c_5 H\log H\)。每一步仍是先固定一个物理前缀再读其中的长度，式中可以在不同前缀上读不同长度。

### 6.2　长圆只在任意一条间隔有界的层列上读

在 WT15 下，WT16、WT19、WT20 右侧的量级也能由指定的 \(\mathcal S\) 上的读数给出，允许将读数门槛 \(B\) 增大为 \(B'\)，正下端 \(c\) 减小为 \(c'\)。WT21 在它自己的条件或 WT16b 下也可如此改写。这里只改动左侧的求和范围及 \(W=(1+c')^T\)，WT15 的原假设不变。

确实原证明只用 WT2 的 \(\mathcal P\) 点。对其中一个充分高的 \(j\)，取最近的 \(s\in\mathcal S,\ s\le j,\ j-s\le m\)，在 WT6 令 \(t=H_j\)。从 \(j\) 开始已知 \(E_j\le B,\ X_j\ge t-C\)，且所有更早的 \(X\le t\)。至多 \(m\) 次反向应用 WT6 给
\[
 E_s\le B',\qquad t-C'\le X_s\le H_s\le t,\qquad
 q_{s+5}\ge16^{-m}q_{j+5}.
\]
最后一式用普通压强单调。由 WT8a 换成 \(d_s\ge c'\)。每个 \(s\) 至多接收 \(m+1\) 份读数，\(X_s/X_j\to1\)，仍有 \(s+5\le N\)。对 WT20 在原证明中取 \([3M,H]\)，转回后仍有 \(X_s\ge M\)。WT21 同样只需把固定宽度改大。WT18 在 \(s\) 本层重新应用，故 WT19 即使各 \(T_s\) 不同也可这样取点。

## 7　对照和范围

**同一四轴表的正例。** 对任意欧氏四维格基 \(L\)，记 \(v=|\det L|\)。固定有限个 \(\mu_k\ge0\)，至少一个为零。取
\[
             Z(L)=\sum_k e^{-\mu_k v}.
\]
四轴和每个斜切都是正整数热谱，标记全零，换基逐项成立。\(u\to\infty\) 时热秩趋于 \(\mu=0\) 的份数。若只留一份 \(\mu=0\) 及 \(m\) 份 \(\mu=\log 2/1024\)，在单位 \(u=1\) 和 \(S_*\) 上有
\[
     K(t)=1+m\,2^{-t},\qquad
     X=\frac{(m+2)^2}{m+4},\qquad Y=\frac{2(m+2)}{m+4}.
\]
逐张表在这个固定尺度上令 \(m\to\infty\)，则 \(E=O(1),\ d\to1\)。固定 \(T\) 时 \(XJ(T)\to (2^T+2)/2-2^{(T+1)/2}\)。在 \(T=\log_2 m+O(1)\) 附近 \(J(T)\asymp1\)，在 \(T\ge2\log_2 m\) 有 \(2J(T)=\log m+O(1)\)。这核对 WT18 的两次转折。若要在同一张表保留非零标记、正压强和固定大平台，可用 [#103 FAMILY (31)–(32)](../../2026-12-14/physical-affinex103/FAMILY.md)。两者均未给出原 Wilson 作用。

**WT1 的总幂次 16 在上述形式类中达到。** 在同一族体积表上取 \(k\to\infty\)，
\(R=2^{16^{k-1}},\ m=R^{2048}\)，每张表逐层保持这一个 \(m\)。在第 \(j\) 层令 \(r=2^{16^j}\)，则
\[
 K_j(t)=1+m r^{-t},\qquad X_j=\frac{(m+r)^2}{m+r^2},
 \quad 2J_j=\log(1+r/m)+\log(1+r^{32}/m)
                        -2\log(1+r^{33/2}/m).
\]
在 \(j=k-1,k\) 分别有 \(r=R,R^{16}\)，两处均 \(r\to\infty,\ r^{32}=o(m)\)，故
\[
      E_{k-1}\sim\tfrac12 R^{32},\qquad
      E_k\sim\tfrac12 R^{512},\qquad
      \frac{E_k}{E_{k-1}^{16}}\longrightarrow2^{15}.
\]
因此若常数对这类共同四轴、全部斜缝、整数谱和非负转移表统一，WT1 的右端不能换成 \(o(E_n^{16})\) 于 \(E_n\to\infty\)。各切面上只需对角非负转移，不要求不可约。没有说明原 Wilson 局域性是否允许更强的界。此例也实现 WT8c 的尺度。第零层 \(E_0=O(1),\ \gamma_0\to-\log 2\)，到 \(k=\log_{16}\log m+O(1)\) 时 \(E_k\sim m^{1/4}/2\)，而全部 \(0\le j\le k\) 的 \(X_j=m+O(m^{1/64})\)。

**只给整数热权的反验。** 取 \(m\) 份单位权、\(k\) 份半权，
\(K(t)=m+k2^{-t}\)。若 \(k/m\to0\)，则
\[
 X=\frac{(m+k/2)^2}{m+k/4},\quad d=\frac{k}{4m+k},\quad
 E=\kappa k+O(k^2/m),\quad
 \kappa=\tfrac14+2^{-33}-2^{-33/2}>0 .
\]
取 \(m=n^2,k=n\)，则 \(\sum p_{n1}d_n^\nu<\infty\) 对任一 \(\nu>0\) 成立，\(J_n\to0\)，而全部充分晚的纪录均有 \(E_n>B\)，\(\mathcal D_B(N)=\log H_N+O_B(1)\)。因此从每层热概率和整数性本身不能在 WT14 中漏算超门槛的对数增量。

另一个数列区分 WT15 的两个条件与 S1。设总份数为 \(m\ge16\)，其中 \(k\) 份为半权，余下的为单位权。通常只写下 \(k=1\) 的一层。每逢 \(m=2^b\) 则依次写下
\[
          k=1,2,\ldots,\lfloor\sqrt m\rfloor,\ldots,2,1 .
\]
依原顺序将所有层编号。此时
\[
 X=\frac{(2m-k)^2}{4m-3k}=m-k/4+O(k^2/m),\quad
 d=\frac{k}{4m-3k},\quad E=\kappa k+O(k^2/m).
\]
在 \(k<2m/3\) 时 \(X\) 对 \(k\) 严格递减，故刷新只出现在 \(k=1\)。相邻 \(X\) 的增量有界，\(E\) 相邻可比且不趋零，满足 WT1 的大小关系。对充分大的固定 \(B\)，\(\mathcal D_B=0\)。每次来回至多有 \(O_B(1)\) 个 \(E>B\) 且紧邻 \(E\le B\) 的位置，故 \(\sum_{j\in\mathcal A_N^*}1/X_j=O_B(1)\)，但 \(E\) 无界。普通层的 \(p_1d^\nu=O_\nu(m^{-1-\nu})\)，每次来回的总和 \(O_\nu(m^{-(1+\nu)/2})\)，几何求和后仍有 \(\sum p_1d^\nu<\infty\)。这里 WT14 失败，说明在这样的费用分布下，实际四轴、斜缝及带标记谱的输入仍承担实质工作。两组数列都没有构造尺度相容的实表，不能据此判定完整表中的必要性。

**留下的缺口。** 本页从单层读数证明 WT1、WT7a–WT7c、WT8a，局部化的计数 WT9 另用 #115 及其所引的聚点谱引理。仍未排除 S1 下 WT21 的累计增长，也未造出满足全部形式输入且热秩沿同一张表无界的模型。没有将固定尺度换表的极限当成沿历史的极限。

## 8　复算

在项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-weighted117/check.py
python3 -I -B math_tools/handoffs/2026-12-15/physical-weighted117/check.py --chain
~~~

只用标准库，只读本页及本地链接。第二条逐行输出所用的 63 个界，u 为上界，l 为下界，235m 的 m 表示时长 24。共枚举 3,794 条可用规则，核对两种外推多项式、WT7b 的八个空间和总幂次 16 的有理上下界，另检验 120 组有理割线、1,155 个补偿层移、三类区间分配、252 组长圆、4,079 个来回位置和 4,440 组二进求和参数。复算不验证聚点谱引理、原作用或物理迹的误差。
