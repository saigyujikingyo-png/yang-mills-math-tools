# 整数平台上首批激发的共同极限与实际指数

更强的全尺度结论及多重平台的完整相谱下界见 [RIGID](RIGID.md)。本页给出其使用的局部比较与整数引理，并独立处理压强指数。

本页有一个前提。对 [ANGLE](../physical-cooling85/ANGLE.md) 的同一张形状表，
\[
 \sup_{r\ge T,\ \mathbf l\in[r,2r]^4}|Z(\mathbf l)-k|\to0,\qquad
 Z(\mathbf l)=\exp[(\prod_i l_i)p(\mathbf l)] .
\]
[INTEGER (25)–(31)](../physical-cooling85/INTEGER.md) 给出正整数 \(k\) 和某个指数 \(c>0\)。如何进到这个区域见 [START](START.md)。以下结论不假设能级简单、解析编号或有限体积阈值已有热力学极限。

对三维空间 \({\bf L}\)，按重数列出从零开始的有序能级 \(E_j({\bf L})\)，空位记 \(+\infty\)。定义
\[
 \begin{split}
 \mathcal B({\bf L})&=(\prod_i L_i)p(\infty,{\bf L}),\quad
 \lambda_j({\bf L})=\mathcal B({\bf L})-E_j({\bf L}),\\
 Z(t,{\bf L})&=\sum_j e^{t\lambda_j({\bf L})},\qquad
 m=\liminf_{T\to\infty} E_{k+1}(T,T,T).
 \end{split}
\]
则 \(m>0\)，允许 \(m=+\infty\)，并且有下列三个结论。

* 对任意 \(T_n\to\infty\) 使 \(E_{k+1}(T_n,T_n,T_n)\to m\)，每个**固定** \(j>k\) 均满足
\[
                        E_j(T_n,T_n,T_n)\to m.                    \tag{C1}
\]
* 在空间 \(T,T,T\)，热时长也是 \(T\)，将归一热权的 \(h\) 阶初等对称和记为 \(\delta_h(T)\)。对任意固定整数 \(h>k\)，
\[
            \liminf_{T\to\infty}\frac{-\log\delta_h(T)}T
                              =(h-k)m.                           \tag{C2}
\]
只取整数 \(T\) 仍成立。若 \(h\le k\) 则极限是零。
* 在任一满足前提的第二层形状表 \(p\) 上，
\[
       \Delta_\xi\ge \liminf_{T\to\infty}
             \frac{-\log e_p(T)}{T}\ \ge\
          \begin{cases} m & k=1,\\ m/2 & k\ge2 .\end{cases}       \tag{C3}
\]
第一步对同一原提取的每个支撑相都成立，约定 \(-\log0=+\infty\)。这些是下界。没有将 \(m\) 认作相中的粒子质量。

## 1　比较固定比例的盒

记 \(D\) 为正实数中的任一紧区间。由 [INTEGER (29)](../physical-cooling85/INTEGER.md) 逐轴扩张可得
\[
 \sup_{\mathbf s\in D^4}|Z(T\mathbf s)-k|\le C_D e^{-c_D T}.
\]
取更大紧区间以包含 \(1,3/2,2\)，由其 (27)–(28)，一致于 \({\bf l}\in D^3\)，
\[
  \max_{j\le k}|T\lambda_j(T{\bf l})|\le C_D e^{-c'_D T},
  \qquad \sum_{j>k}e^{T\lambda_j(T{\bf l})}\le C_D e^{-c_D T}.    \tag{C4}
\]
尤其 \(T\mathcal B\) 指数小，且 \(m>0\)。以下可把 \(c_D,c'_D\) 都换成更小的共同正数。

变一根空间轴，由 \(x\) 到 \(x'\)，其余两根为 \(Y,Z\)。取 \(r<\min(x,x')\)，\(g(u)=uYZ[p(\infty,u,Y,Z)-p(\infty,\infty,Y,Z)]\)。[ANGLE (2)](../physical-cooling85/ANGLE.md) 给出
\[
 K^{-1}E_j(x,Y,Z)-g(r)\ \le E_j(x',Y,Z)
          \le K\{E_j(x,Y,Z)+g(r)\},\quad
 K=\max\{(x'-r)/(x-r),(x-r)/(x'-r)\}.                            \tag{C5}
\]
其中 \(0\le g(r)\le\mathcal B(r,Y,Z)\)。无穷能按秩恒定理解。若 \(x/T,x'/T,Y/T,Z/T\) 在 \(D\) 内，取 \(r/T=\min D/2\)，附加项指数小。更精确地，用 (2) 先估 \(g-E_j\) 的差，再对 \(g\) 本身取首级，得
\[
 |E_j(x',Y,Z)-E_j(x,Y,Z)|
      \le (K-1)(2g(r)+E_j(x,Y,Z)).
\]
故沿中心值有界的序列，\(E_j(T{\bf l})\) 在紧比例盒上一致有界且等度 Lipschitz。结论也适用于把 \(T_n\) 舍入到相邻整数。

## 2　排除有限批独立激发

设 \(m<\infty\)。若 (C1) 不成立，抽子列后存在固定 \(K>k+1\) 和小的 \(\delta\in(0,m/8)\) 使
\[
 E_{k+1}(T_n,T_n,T_n)\to m,\qquad E_K(T_n,T_n,T_n)\ge m+8\delta.
\]
取 \(I=[1-\eta,1+\eta]\) 充分窄，由 (C5)，对大 \(n\) 和所有 \({\bf l}\in I^3\)，写 \(e_{a,n}({\bf l})=-\lambda_a(T_n{\bf l})\)，有
\[
 m/2\le e_{k+1,n}\le m+\delta,\qquad e_{K,n}\ge m+6\delta .
\]
再取子列，\(e_{k+1,n}\) 一致趋于连续的对称函数 \(f\)，\(f(1,1,1)=m\)。

对 \(t\in I,\ {\bf l}\in I^3\) 有一致展开
\[
 Z(T_nt,T_n{\bf l})=k+P_n(t;{\bf l})+H_n(t;{\bf l})
                          +O(e^{-(m+3\delta)T_n}),
 \qquad H_n(t;{\bf l})=\sum_{a=k+1}^{K-1} e^{-T_nt e_{a,n}({\bf l})}. \tag{C6}
\]
\(P_n\) 属于 \(\mathrm{span}(t,\ldots,t^r)\)。\(r\) 是用 (C4) 对头 \(k\) 个指数作泰勒展开所取的固定充分大次数。尾端 \(\ge K\) 用短时间 \(\tau T_n\) 的迹有界和
\((1-\eta-\tau)(m+6\delta)>m+3\delta\) 控制。取 \(\eta,\tau>0\) 足够小还使 \((1+\eta)(m+\delta)<m+2\delta\)。没有要求 \(P_n\) 小于 \(H_n\)。

**换轴消去多项式。** 以下固定 \(y,z\in I\)，省略这两个自变量。若存在 \(t_0,x_0\in I\) 使 \(t_0 f(x_0)<x_0 f(t_0)\)，可取非退化闭区间 \(U,V\subset I\) 和 \(d>0\)，使
\[
 B=\max_{t\in U,x\in V} t f(x),\quad
 B+3d<\min_{t\in U,x\in V}x f(t),\qquad B+3d<m+3\delta .
\]
交换 (C6) 的 \(t,x\) 得
\[
 H_n(t;x)=P_n(x;t)-P_n(t;x)+O(e^{-(B+2d)T_n}).
\]
取 \(U\) 右三分之一内的 \(r\) 个不同固定点 \(v_i\)，用 \(0,v_1,\ldots,v_r\) 对 \(P_n(t;x)\) 插值，零点的函数值为零。在 \(U\) 左三分之一 \(U'\) 上，系数 \(a_i(t)\) 一致有界。上式减去其在 \(v_i\) 的加权值，得到
\[
 H_n(t;x)=Q_{n,t}(x)+\sum_i a_i(t) H_n(v_i;x)+O(e^{-(B+2d)T_n}),
 \quad Q_{n,t}(x)=P_n(x;t)-\sum_i a_i(t)P_n(x;v_i).
\]
\(Q_{n,t}\) 在 \(x\) 上次数至多 \(r\)，且常数项为零。

令 \(a_n=\min_{x\in V} e_{k+1,n}(x)\)，与 \(t\) 无关。因 \(v_i-t\) 一致正且 \(a_n\ge m/2\)，对 \(t\in U'\) 有
\[
  \|e^{T_n t a_n}(H_n(t;\cdot)-Q_{n,t})\|_{C(V)}=o(1),
  \qquad 1\le\|e^{T_nt a_n}H_n(t;\cdot)\|_{C(V)}\le K-k-1.        \tag{C7}
\]
这里 \(t a_n\le B+d\) 对大 \(n\) 成立。

**整数计数迫使矛盾。** 在 \(V\) 取可数稠密集，含 \(r\) 个不同的正插值节点。沿同一子列，对集内每个 \(x\) 及 \(k<a<K\)，
\[
 T_n(e_{a,n}(x)-a_n)\longrightarrow L_a(x)\in[0,\infty].
\]
由 (C7)，对每个 \(t\in U'\)，多项式 \(e^{T_n t a_n}Q_{n,t}\) 在这 \(r\) 个节点和零点收敛，因此在 \(V\) 一致收敛。其极限 \(Q_t\) 由零常数项和这 \(r\) 个节点处的值 \(\sum_a e^{-t L_a(x)}\) 唯一确定。按同一插值公式把 \(Q_t\) 定义到一切 \(t>0\)，无穷指标给零。对稠密集的每个点，实解析恒等式遂给
\[
                  Q_t(x)=\sum_a e^{-t L_a(x)}
                               \qquad(t>0).
\]
现在取 \(t\downarrow0\)。只在有限个指数的和中取极限，得到多项式 \(Q_{0+}\) 在该稠密集上取非负整数值。它在区间上只能为常数，而常数项为零。所以每个插值节点上都没有有限 \(L_a\)，\(Q_t\) 恒为零，违背 (C7) 的下界。

交换 \(x,t\) 排除反方向的严格不等式。于是 \(t f(x,y,z)=x f(t,y,z)\) 在 \(I^4\) 成立，空间轴对称给出
\[
                      f(x,y,z)=mxyz.
\]
任取 \(1-\eta<\theta<1\)，沿 \(\theta T_n\) 首激发趋于 \(m\theta^3<m\)，违背全尺度下极限的定义。这证明 (C1)。若 \(m=\infty\)，有序性直接给出结论。

## 3　固定阶外幂

写 \(q_i=e^{-TE_i}/\sum_j e^{-TE_j}\)。固定 \(0<\tau<1\)，(C4) 与短时间的迹给
\[
 \sum_{i>k}q_i\le C_\tau e^{-(1-\tau)T E_{k+1}(T,T,T)} .
\]
\(h!\delta_h\) 是独立抽 \(h\) 次且所有指标相异的概率，至少 \(h-k\) 次必须落在尾部。用上式和并集界再送 \(\tau\downarrow0\) 得 (C2) 的下界。若 \(m<\infty\)，在 (C1) 的序列上用 \(\delta_h\ge\prod_{j=1}^h q_j\)，结合 (C4)，给出反向。\(q_j\to1/k\) 对 \(j\le k\) 成立。(C5) 允许舍入到整数，故限制到整数的结论相同。

## 4　恢复原始指数

任取 \(0<\sigma<m\)。取 \(\epsilon,\tau>0\) 充分小，令 \(D=[1,1+2\epsilon]\)。由 (C5) 每次选 \(r=\epsilon T\)，得到
\[
 \inf_{{\bf l}\in D^3} E_{k+1}(T{\bf l})
 \ge \left(\frac{1-\epsilon}{1+\epsilon}\right)^3
                      E_{k+1}(T,T,T)-o(1).
\]
因此对大 \(T\)，所有 \(s\in D\)，\(Z(Ts,T{\bf l})\) 的尾部 \(j>k\) 均为 \(O(e^{-\sigma T})\)。这里先使 \((1-\tau)((1-\epsilon)/(1+\epsilon))^3m>\sigma\)，再用时间 \(\tau T\) 的迹上界和 (C4)。同 §2，头部展开到固定充分大次数，给出
\[
 Z(Ts,T{\bf l})-k=P_{T,\bf l}(s)+O(e^{-\sigma T}),\qquad
 P_{T,\bf l}(0)=0.
\]
记 \(M_D(T)=\sup_{\mathbf s\in D^4}|Z(T\mathbf s)-k|\)。用 \([1+\epsilon,1+2\epsilon]\) 内的固定节点和零点逐轴插值。每步只需前一式的一致误差，最终所有正节点都在 \((1+\epsilon)D\)。所以
\[
 M_D(T)\le C M_D((1+\epsilon)T)+C e^{-\sigma T}.
\]
迭代向前，第 \(n\) 步的余项 \(C^n M_D((1+\epsilon)^n T)\) 按已有指数界趋零。其余各项的和为 \(O_\sigma(e^{-\sigma T})\)。

在余轴等于 \(T\) 时取时间 \(T,(1+\epsilon)T,(1+2\epsilon)T\)，令 \(u_i=e^{T\lambda_i(T,T,T)}\)。二阶差分给
\[
   \sum_i u_i(1-u_i^\epsilon)^2\le 4 M_D(T).
\]
因 \(u_1=\exp[T^4p(\infty,T,T,T)]\ge1\)，得到 \(T^4p(\infty,T,T,T)=O_\sigma(e^{-\sigma T/2})\)。若 \(k=1\)，直接用 \(u_1\le Z(T,T,T,T)\) 即得 \(O_\sigma(e^{-\sigma T})\)。再用 \(e_p(T)\le T p(\infty,T,T,T)\)，送 \(\sigma\uparrow m\)，由 [COOL (13)](../physical-cooling85/COOL.md) 及 [WINDOW (7)](../physical-audit84/WINDOW.md) 得 (C3)。

上述恢复没有把 [INTEGER](../physical-cooling85/INTEGER.md) 第一步的大常数带进最终指数。若 \(m<\infty\)，同一二阶差分中第 \(k+1\) 项在 (C1) 序列上还给 \(4M_D(T_n)\ge e^{-mT_n+o(T_n)}\)。多重头部时，正负微小分裂的一阶项可能抵消，故这里保留了平方根损失。
