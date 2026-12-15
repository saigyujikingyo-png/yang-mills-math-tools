# 单位长轴的费用与压力判据

采用 [SHAPES](SHAPES.md) 的普通实表和 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的初值回传前提。另用 [第 85 轮压力 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 和 [有序根比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)。本页直接用压力时，无须 [TRIANGLE (T10)](../physical-flataudit103/TRIANGLE.md)。把输入改写成半缝极限时使用原格 [SEAM (1)–(3)](../../2026-12-13/physical-shear86/SEAM.md)。

用 \(u_n=2^n u_0\) 归一。记
\[
 \begin{gathered}
 \Pi_n(x,y,z)=64u_n^4 P(\infty,xu_n,yu_n,zu_n),\\
 a_n=\Pi_n(2,4,8),\quad t_n=\Pi_n(1,4,8),\quad
 \delta_n=t_n-a_n\ge0,\quad V_N=\sum_{n_0\le n<N}\delta_n,\qquad
 \kappa=\frac{17161}{3225}.
 \end{gathered}
\]
对同一张第二层表有
\[
                    \boxed{\qquad
             \delta_n=\lim_{H\to\infty}\frac{-\log\rho_n(H)}H .
                    \qquad}                                       \tag{12}
\]
这里 \(\rho_n(H)\) 是 [SHAPES](SHAPES.md) 中时长为 1、空间为 \((4,8,2H)\) 的长轴半移比。极限按半长 \(H\) 计。只在固定 \(n\) 先取每个有限形状的原两层极限，最后作长轴极限。

以下各条均给严格初值和指定支撑相的共同正隙。
\[
 \boxed{\begin{array}{ll}
 \mathrm{I}.&
   \displaystyle\sum_N\frac{\exp(-\kappa V_N)}{1+V_N}=\infty,\\[4pt]
 \mathrm{II}.&
   \displaystyle\delta_n\to0,\qquad
   \sum_N\frac{\exp(-\lambda V_N)}{1+V_N}=\infty
          \quad\text{对某个固定 }\lambda>\kappa/3 .
 \end{array}}                                                      \tag{13}
\]
第一条含端点 \(V_N\le(3225/17161)\log N+O(1)\)，允许稀疏大费用。第二条特别允许
\(\delta_n\to0,\ \liminf_N V_N/\log N<9675/17161\)。
未得第二条的等号。式 (12) 规定了新输入，不能把 \(\delta_n\) 认作固定 \(H=16\) 的 \(b_n(16)/16\)。

**(12) 的证明。** 换轴后，原缝配分为
\[
      e^{H a_n}\sum_i\chi_i e^{-H w_{ni}}
\]
其中 \(w_{ni}\) 是 \(G_n\) 空间 \((2,4,8)\) 的首值归一无量纲能量，\(\chi_i=\pm1\) 是沿 2 轴半移的标记。由 SEAM，全部零能根的标记为一。故括号内之和趋于正整数。原普通配分按 \(2H\) 作时间，首指数为 \(Ht_n\)，余下普通迹也趋于正整数。两者相减取对数增长率即得式 (12)。

## 1　一个压力势

沿 [SHAPES](SHAPES.md) 用 \(p_n=G_n(1)\) 及 \(G_n(16)=p_{n+1}\)。定义
\[
 S_n(x)=\log\sum_i e^{-x w_{ni}}=G_n(x)-x a_n,\quad
 S_n=S_n(1),\qquad d_n=S_n(1)-S_n(16)\ge0 .
\]
本页 \(d_n\) 是热对数迹差，与 SHAPES 的带形状参数 \(d_n(H)\) 分开。有
\[
       \Delta p_n=15a_n-d_n,\qquad
       \Delta S_n=16a_n-a_{n+1}-d_n.                              \tag{14}
\]
置 \(B_n=\Pi_n(\infty,4,8),\ R_n=\Pi_n(\infty,\infty,4)\)。由 (P3) 与逐轴单调，有三个非负数
\[
      x_n=t_n-4a_n+3B_n,\qquad
      y_n=t_n-64 B_{n-1}+3R_n,\qquad
      z_n=t_n-256 R_{n-2}.
\]
第一项用 1 到 2 的比较。第二项用
\(t_n\ge\Pi_n(1,4,\infty)\)，再从 1 到 2，且 \(\Pi_n(2,4,\infty)=16B_{n-1}\)。第三项是 \(t_n\ge\Pi_n(1,\infty,\infty)\)。

定义
\[
 J_n=49152 B_{n-1}+2304(R_{n-2}+R_{n-1}),\quad
 Q_n=p_n-J_n/3225,\quad
 L_n=(16384 x_n+768 y_n+9 z_n)/3225.
\]
相邻尺度换单位后
\[
 J_n=3072\Pi_n(2,4,\infty)
         +9\Pi_n(1,\infty,\infty)+144\Pi_n(2,\infty,\infty).
\]
三项压力均不超过 \(p_n\)，因 \(p_n=64u_n^4 P(u_n,2u_n,4u_n,8u_n)\)。三个系数之和为 3225，故 \(Q_n\ge0\)。消去 \(B,R\) 后有
\[
 \boxed{\qquad \Delta Q_n=\kappa\delta_n-L_n-d_n .\qquad}         \tag{15}
\]
确实 \(3225L_n=17161\delta_n-48375a_n+\Delta J_n\)。

逐次把 \(4,8\) 置为无穷，各次以 2 作短端用 (P3)，得 \(B_n\le(1/4+1/16)a_n\)。同理把 \(4,8,16\) 依次置为无穷，得 \(a_{n+1}=16\Pi_n(4,8,16)\le(21/4)a_n\)。各次比较的短端压力最多为 \(a_n\)，因其余轴都不短于对应的 \(4,8\)。因此
\[
       \delta_n\ge\tfrac{33}{16}a_n,\qquad
       \delta_n\le3a_n+x_n,\qquad
       \Delta S_n\ge\tfrac{43}{4}a_n-d_n,\qquad
       |Q_n-S_n|\le C\delta_n.                                   \tag{16}
\]
末式用 \(J_n/3225\le t_n\)。

## 2　局部恢复，仅需有序根

先证一个共同分段结论。设某一非负势 \(W_n\) 满足
\[
  W_{n+1}-W_n=\kappa\delta_n-E_n,\qquad E_n\ge c(L_n+d_n),\qquad
  |W_n-hS_n|\le C(\delta_n+d_n+\eta_0),                           \tag{17}
\]
其中 \(h\ge1,\ c>0,\ \eta_0<\infty\) 固定。则无严格初值时
\[
        \sum_N \frac{\exp(-\kappa V_N/h)}{1+V_N}<\infty .           \tag{18}
\]
取 \(W=Q,\ E=L+d,\ h=1,\eta_0=0\) 即给 (13) 第一条。

按 \(k=\lfloor\kappa V_n\rfloor,\ j=\lfloor\sum_{n_0\le i<n}E_i\rfloor\) 在有限前缀中分段。每段 \([a,b]\) 取
\[
       l=(W_{n_0}+k+1-j)/h,\qquad M=e^l.
\]
有 \(l\ge0,\ l-2/h\le W_n/h\le l\)。末点另计，内部步 \(a\le n<b\) 满足 \(\sum E_n\le1,\ \sum\kappa\delta_n\le1\)。取两个充分小的正常数 \(\varepsilon,\zeta\)。删除
\[
         E_n>\varepsilon/M \qquad\text{或}\qquad \delta_n>\zeta
\]
的点。删点至多 \(C(1+M\sum_{a\le i<b} E_i)\) 个。以下每条未删串的首尾可各删一项。所有常数可依赖 (17) 的固定常数。

未删点有 \(K_n=\exp S_n\asymp M\)，且
\[
 \sum_i e^{-w_{ni}}(1-e^{-15w_{ni}})= K_n(1-e^{-d_n})\le C\varepsilon .
\]
故无编号落在 \([1/100,1]\)，因为单项在此有严格正下界。记 \(m_n=\#\{w_{ni}<1/100\}\)。在前部 \(1-e^{-w}\le C e^{-w}(1-e^{-15w})\)，其余项的热权和至多 \(C\varepsilon\)。故
\[
                    |K_n-m_n|\le C\varepsilon,\quad m_n\asymp M . \tag{19}
\]

若 \(n-1,n,n+1\) 都在同一未删串上，用 (R2) 依次把 \(2,4,8\) 三条空间边加倍，左端取原边的一半，倍率均为 3。各次 \(u_n g(x')\) 至多为 \(8,16,32\) 倍的 \(a_{n-1}\)，因为所取短端的截面体积依次是 \(32,64,128\) 个 \(u_n^3\)，三条边都不小于 \(u_n(1,2,4)\)，而 \(64 u_{n-1}^4=4u_n^4\)。计入时间单位的加倍，有
\[
 w_{n+1,i}\ge \tfrac2{27}w_{ni}
     -2(\tfrac89+\tfrac{16}3+32)a_{n-1}.
\]
由 (16)，先取 \(\zeta\) 充分小，任一 \(w_{ni}\ge1\) 都给 \(w_{n+1,i}>1/100\)。故 \(m_{n+1}\le m_n\)。另一方面 \(\Delta S_n\ge-d_n\)，所以 \(K_{n+1}\ge K_n-C\varepsilon\)，由 (19) 和整数性必有 \(m_{n+1}=m_n\)。因此
\[
 |\Delta S_n|\le C\varepsilon/M,\qquad
 a_n+\delta_n\le C\varepsilon/M .                                \tag{20}
\]
后式用 (16) 的第三、第二项和 \(x_n\le C E_n\)。

**回到原盒的局部引理。** 在 [SHAPES (2)–(3)](SHAPES.md) 中固定 \(n\) 令 \(U\to\infty\)。由普通谱端点
\(q_n(U)\to S_n,\ C_n(U)\to14\delta_n,\ \alpha_n(U)\to d_n\)，故
\[
       D_n^*(16)\le2(14\delta_n-\Delta S_n),\qquad
       q_n(16)=S_n+d_n/15 .
\]
由 (20)，\(D_n^*(16)+|\Delta q_n(16)|\le C\varepsilon/M\)。原盒的普通差由 \(C_n(16)=D_n^*(16)+\Delta q_n(16)\) 控制。沿用 [SHAPES §3](SHAPES.md) 中原盒 \(X_n,Y_n\) 的记号，先由 [ONE (25)](../physical-turnaudit103/ONE.md) 得
\[
       |\log X_n-S_n|\le C\varepsilon/M.
\]
再用 ONE (27) 的标量不等式，因 \(\gamma_n(16)\le D_n^*(16)\)，有
\(\log(X_n/Y_n)\le C\varepsilon/M\)。故整条去端后的串满足 [LOCAL (29)](../physical-turnaudit103/LOCAL.md)，取同一个 \(m=m_n\)，常数可由 \(\varepsilon\) 选得任意小。没有调用动量估计。无严格初值时，此串至多长 \(C(1+l)\)。故原段长至多
\[
          C(1+l)\left(1+e^l\sum_{a\le i<b}E_i\right).
\]
对 (18) 求和每段至多付
\(C(e^{-k/h}+e^{-j/h}\sum_{a\le i<b}E_i)\)。
给定 \(k\) 时 \(j\le W_{n_0}+k+1\)，给定 \(j\) 时各段内计入的 \(E_i\) 总和至多一。故 (18) 成立。

## 3　小单位费用另外恢复两份对数迹

现假设 \(\delta_n\to0\)，从而 \(a_n\to0\)。取固定 \(r>4,\ 0<\eta<1/16\)。充分晚时所有编号均有
\[
        w_{ni}\ge\eta\quad\Longrightarrow\quad
                     w_{n+1,i}\ge w_{ni}/r .                       \tag{21}
\]
确实，在 (R2) 的三次加倍中，用充分小的固定正左端 \(\tau u_n\) 使倍率之积小于 \(2r\)，因为 \(\tau\downarrow0\) 时该积趋于 8。取固定 \(d\) 使 \(2^{1-d}\le\tau\)。各次附加平移乘 \(u_n\) 后至多 \(C_\tau a_{n-d}\to0\)，用同一压力比较。常数独立于序号，可被 \(\eta\) 与倍率严格余量吸收。

记 \(K_n(t)=\exp S_n(t)\)。对 \(j=1,2\) 取截断热迹
\[
    M_n^{(j)}=\sum_i e^{-r^j\max(w_{ni},\eta)},\qquad
    U_n^{(j)}=\log M_n^{(j)}+r^j\eta\ge0 .
\]
这里加上的常数使 \(U\) 非负，首根一直保留。最重要的是先对每份热迹作差。若 \(w_{ni}<\eta\)，本根贡献不能增加。若 \(w_{ni}\ge\eta\)，用 (21)。逐项求和得到
\[
  M_{n+1}^{(j)}-M_n^{(j)}
       \le K_n(r^{j-1})-K_n(r^j),\qquad
  M_n^{(j)}\ge e^{-r^j\eta}K_n(r^j).
\]
由 \(\log(1+c(e^x-1))\le cx\) 于 \(c\ge1,x\ge0\)，有
\[
 \begin{split}
    \Delta U_n^{(j)}
       &\le e^{r^j\eta}[S_n(r^{j-1})-S_n(r^j)],\\
    \Delta(U_n^{(1)}+U_n^{(2)})
       &\le e^{r^2\eta}[S_n(1)-S_n(r^2)]
        \le e^{r^2\eta}\frac{r^2-1}{15}\,d_n .
 \end{split}                                                       \tag{22}
\]
最后用时间凸性与 \(r^2>16\)。式 (22) 对任何大小的 \(d_n\) 有效，没有每步的常数余量。同时
\[
       S_n-\tfrac{r^2-1}{15}d_n
                  \le U_n^{(j)}\le S_n+r^2\eta.
\]
固定任意 \(0<\theta<1\)，先取 \(r>4\) 充分接近 4，再取 \(\eta>0\) 充分小，使
\(\theta e^{r^2\eta}(r^2-1)/15<1\)。
在足够晚的尾段上，取
\[
 W_n=Q_n+\theta(U_n^{(1)}+U_n^{(2)}),\qquad h=1+2\theta.
\]
由 (15)、(16)、(22)，它满足 (17)，可取 \(\eta_0=r^2\eta\)。改变有限起点不影响级数的敛散。故 (18) 成立。对于任一 \(\lambda>\kappa/3\) 可取 \(\theta<1\) 使 \(\kappa/h\le\lambda\)，给出 (13) 的第二条。

## 4　同一份短圆两片的直接读法

在空间 \(u_n(2,4,8)\) 上读完整对径两片根核 \(A_n\)，时长为 \(u_n\)。设
\[
 \begin{split}
     v_n&=\log\frac{K_{n+1}(1)}{K_n(16)}
       =-\log\|A_{n+1}\|_{\rm op}^2
          +16\log\|A_n\|_{\rm op}^2-\log\operatorname{Tr} A_n^{32}\\
        &=16a_n-a_{n+1}\in[(43/4)a_n,16a_n] .
 \end{split}                                                       \tag{34}
\]
第一行只用每尺度同一只短圆的幂和范数，因 \(K_n(16)=\operatorname{Tr} A_n^{32}/\|A_n\|_{\rm op}^{32}\)。第二行由 (14)、(16)。可将 (13) 中的 \((\kappa,\delta_n)\) 换为 \((1,v_n)\)。确实以 \(Q_n=S_n,\ L_n=0\) 用 (14) 代替 (15)，(17) 和过窗论证原样成立。局部 (20) 的 \(a_n\) 估计不变，\(\delta_n\le t_n\le16 a_{n-1}\)，故只需在每条未删串额外去一项左端。本判据完全不需要观测缝比，短圆的空间也改为 \((2,4,8)\)。

记 \(V_N'=\sum_{n_0\le n<N}v_n\)，则
\[
 V_N'=S_N-S_{n_0}+\sum_{n_0\le n<N}d_n
       =\log\frac{K_N(1)}{K_{n_0}(1)}
          +\sum_{n_0\le n<N}\log\frac{K_n(1)}{K_n(16)} .
\]
特别地，\(V_N'\le\log N+O(1)\) 沿一列成立即足够。若 \(v_n\to0\)，可放宽至 \(\liminf_N V_N'/\log N<3\)。

## 5　另两种直接压力输入

若只知 \(a_n=\Pi_n(2,4,8)\)，无需先取得 \(\delta_n\)。将 (17) 中的费用改成 \(15a_n\)，取 \(Q_n=p_n,\ L_n=0\) 即有 (15) 型恒等式。但 (20) 还要把 \(t_n\) 一起控住。逐轴压力单调给
\[
                 t_n\le16 a_{n-1}.
\]
因此在每条未删串再去一项左端，仍有 \(\delta_n\le C\varepsilon/M\)。相同证明给出 (13) 中 \((\kappa,\delta_n)\) 换成 \((15,a_n)\) 的两条版本。对 \(\delta_n\) 本身，(16) 显示 \(\delta_n\to0\) 与 \(a_n\to0\) 等价。

也可直接使用 \(t_n\)。将三条压力余量按原权重相加，
\[
                17161t_n-65536a_n+\Delta J_n=3225 L_n.
\]
从而 \(Q_n'=p_n-(15/65536)J_n\ge0\)，
\(\Delta Q_n'=(15\cdot17161/65536)t_n-(15\cdot3225/65536)L_n-d_n\)。
因 \(a_n\le t_n,\ |Q_n'-S_n|\le C t_n\)，同样给 (13) 中 \((\kappa,\delta_n)\) 换成 \((15\cdot17161/65536,t_n)\) 的两条版本。以上均为充分条件，未验证实际运行有这些压力衰减。
