# 只检验扇区内部，允许每张表有自己的能量原点

本页把[第 62 轮 (15)–(23)](../../2026-12-12/arc-pressure62/BAND.md) 的推导用于真实扇区。可以在[第 64 轮 (185)](../../2026-12-12/variance64/TWIST.md) 直接取 \(\lambda=0\) 来检验**物理隙**。这里不主张对普通全谱曲率仍有 (185) 的比较。另有完全不含普通中性谱的检验。

## 1　允许的谱表

取有限族正自伴转移 \(T_a\)，标签 \(a\) 在本页只表示扇区，格距仍为 \(1/d\)。各项可取以下任意一种。

1. [T16](PAIR.md) 的普通压缩 \(K\)。
2. 静态磁表 \(T_m\) 的任一电角色子空间，包括 \(m=0\)，或若干电角色的和。只用避开全部截口的无绕局域读数，故其插入核保持这些空间。

给固定权 \(b_a\ge0\)，\(B_*=\max(1,\sum_a b_a)\)。写 \(h_a\) 为 [T23](PHASE.md) 或 [T41](TWIST.md) 中相应的权。要求存在 \(\kappa>0\)，使原提取的每个共同聚点都满足
\[
                      \sum_a b_a h_a(\xi)\ge\kappa
                                 \qquad \gamma\text{ 几乎处处}.      \tag{T56}
\]
可以用下列**已经证明**的选择。

| 谱表 | 权 | \(\kappa\) |
|---|---|---|
| 单个 \(K\) | 1 | \(1/D\) |
| 普通电中性 | 1 | \(|\mathcal C|^{-3}\) |
| 所有 \(m\) 的电中性 | 各 1 | \(|\mathcal C|^{-3}\) |
| \(m(u)\) 全磁表及普通各电荷，固定 \(u\ne1\) | 磁表 1，普通 \(1-\Re\chi_y(u)\) | 1 |
| \(m(u)\) 各电荷及普通 \(y\) 轴非中性各电荷 | 逐项使用上一行的权 | 1 |

后两行用 [T52](LINK.md)。零权项可全去掉。若电角色集合按任意互斥子集进一步划分，保持原权，结论不变。**反射符号不自动允许划分**，因为一个局域词会连接不同符号。只有被所有待用词保持的扇区才能在下文各自减去自己的能量原点。对称平均后的加强版见 [CUBIC](CUBIC.md)。

对每个固定原格，记
\[
 \begin{gathered}
        Z_a(t)=\operatorname{Tr}T_a^{td},\qquad
        F_a(t)=\log Z_a(t),\qquad Z=\operatorname{Tr}T^{Rd},\\
        E_i^a=-d\log\lambda_i(T_a),\qquad
        \nu_{a,t}(i)=e^{-t E_i^a}/Z_a(t),\qquad
        \theta_a=b_a Z_a(R)/Z .
 \end{gathered}
\]
只保留正根，空表权为零且整项删掉。各表作用的标量归一与 \(Z\) 相同。可在形成 \(\theta\) 后将各自能量平移任意常数。\(K\) 中的投影在改变时间长度时保持同一原空间片定义。各项 \(Z_a(R)\le Z\)，且 \(\kappa\le\liminf_R\liminf_N\sum\theta_a\le B_*\)。相应的 \(\sum b_a Z_a(t)\) 也可用作一份正谱和。

## 2　物理开窗给一个共同有界插入

若有某个支撑相在 \(0<E<g\) 有谱，存在 \(0<\epsilon<g_1<g,\ q_0>0\) 和一份真实原格局域带读数 \(|U|\le1\)，宽 \(w=2\)，在原提取的充分大盒、每盒充分细格上同时满足
\[
 \begin{split}
      p=R/w\in2\mathbb N,\quad \alpha=1-2/p,\quad L=R-2w,\quad
      \mathcal I_a=\{(i,j):\epsilon\le E_j^a-E_i^a\le g_1\},\\
      c^a_{ij}=b_a Z^{-1}e^{-L E_i^a}|B^a_{ij}|^2,\qquad
      {c'}^a_{ij}=c^a_{ij}e^{-L(E_j^a-E_i^a)},\qquad
          \sum_a\sum_{\mathcal I_a} c^a_{ij}\ge q_0 ,
 \end{split}                                                       \tag{T57}
\]
其中 \(B^a\) 为 \(U\) 的真带核在该扇区的限制或压缩。

先对小盒真点词 \(V\) 作 [T31](SPECTRAL.md)。用 (T56) 比较所有共同聚点，能差窗内某 \(0\le f\le1\) 连续紧支测试给严格正的统一下端。加宽到 \(w=2\) 时按新的 (T29) 展开即可，固定 \(t\) 的反射矩未变。现在用 [PHASE §3](PHASE.md) 的统一有界代理 \(C_{V,l}\)。若 \(a=K\)，用 (T28) 上控 \(Q_0^a(V-C_{V,l})\)。若是磁表电荷，用 [T40](TWIST.md) 在三个空间轴对 \(F=(\overline{J(V-C_{V,l})})(V-C_{V,l})\) 作反射。八份拷贝的十六个词全分离，棋盘根费用随代理的精度趋零。再取有限傅里叶组合，得所有 \(Q_0^a(V-C_{V,l})\) 都可任意小。插入矩阵元的加权 \(\ell^2\) 三角不等式把 \(f\) 测试的严格下端保留到一个固定代理上，除以统一幅度即得 (T57)。此处不必让代理在随体积增长的两个时距之间达到指数精度。

## 3　分别减去扇区均值

由逐核支配和正反带交替闭合，
\[
           \operatorname{Tr}|B^a|^p\le Z .
\]
对 \(K\) 直接用逐点非负的压缩核，真带插入的绝对值被 \(K^{wd}\) 控制。对电角色，先在全磁表用 \(\operatorname{Tr}|B|^p\le Z_{m,0}\le Z\)，再压到相应子空间。对任意非负表 \(u_i^a\)，逐块 Schatten Hölder 或在带权直和上作 Hölder，得
\[
 \begin{split}
    \sum_{a,i,j} c^a_{ij}(u_i^a)^\alpha
         &\le B_*^{1-\alpha}
               \left(\sum_a\theta_a E_{\nu_{a,R}}u^a\right)^\alpha,\\
    \sum_{a,i,j} {c'}^a_{ij}(u_j^a)^\alpha
         &\le B_*^{1-\alpha}
               \left(\sum_a\theta_a E_{\nu_{a,R}}u^a\right)^\alpha .
 \end{split}                                                       \tag{T58}
\]
第一行中合成的迹为 \(\sum_a b_a\operatorname{Tr}[(T_a^{Rd}u^a)^\alpha B^a (B^a)^*]/Z\)，第二行交换带核与其伴随。指数 \(1/\alpha,p/2\) 恰共轭。

在 (T57) 的窗中对**每个 \(a\)** 取任意实 \(m_a\)，用
\(\epsilon\le|E_i^a-m_a|+|E_j^a-m_a|\)。按权 \(c^a_{ij}\) 取 \(2\alpha\) 次范数，第一项用 (T58)，第二项先用 \(c^a_{ij}\le e^{\alpha R g_1}{c'}^a_{ij}\)，再用 (T58)。取各自均值，得到
\[
 \boxed{\quad
     \sum_a\theta_a F_a''(R)
        =\sum_a\theta_a\operatorname{Var}_{\nu_{a,R}}E^a
        \ \ge\
        \frac{\epsilon^2 q_0^{1/\alpha}}
          {B_*^{(1-\alpha)/\alpha}(1+e^{Rg_1/2})^2}.
                       \quad}                                    \tag{T59}
\]
导数用同一转移的谱幂，裸耦合不动。这里没有扇区间均值差的代价。对反射符号的两指标不同时，第一句三角不等式无法各自选不同的 \(m_a\)。

若各扇区有各自的一组能量 \(I_a\) 满足
\((I_a-I_a)\cap[\epsilon,g_1]=\varnothing\)，每对窗中跃迁至少有一端在 \(I_a\) 外。用 (T58) 的指示函数版本得
\[
       \sum_a\theta_a\nu_{a,R}(I_a^c)
       \ge\left[
          \frac{q_0}{B_*^{1-\alpha}(1+e^{\alpha Rg_1})}
           \right]^{1/\alpha}.                                    \tag{T60}
\]
因而即使每张表有多簇不同的热能量，只要簇内宽度趋零且簇间能差至少为待检的 \(g\)，统一的指数小外尾仍足够。无需把所有近简并根以同一中心合并。

## 4　三时长的有限差分

对 \(0<t\le R\)，置
\[
  \mathcal L_a(t,R)=F_a(t)+F_a(R)-2F_a((t+R)/2),\quad
  f_i^a=\sqrt{\nu_{a,t}(i)/\nu_{a,R}(i)}.
\]
在每张非空表有
\[
  1-e^{-(R-t)(E_j^a-E_i^a)/2}
     =(1-f_i^a)+ e^{-(R-t)(E_j^a-E_i^a)/2}(f_j^a-1).
\]
按上一节同样取范数。这次第二项用
\(c^a_{ij}e^{-\alpha(R-t)(E_j^a-E_i^a)}
 ={c'}^a_{ij} e^{\alpha t(E_j^a-E_i^a)}\)。利用
\(E_{\nu_{a,R}}|1-f^a|^2=2(1-e^{-\mathcal L_a/2})\le\mathcal L_a\)，得到
\[
 \sum_a\theta_a\mathcal L_a(t,R)
       \ge \frac{q_0^{1/\alpha}(1-e^{-(R-t)\epsilon/2})^2}
                    {B_*^{(1-\alpha)/\alpha}(1+e^{tg_1/2})^2}.
                                                                    \tag{T61}
\]
若只知道合并配分 \(\mathcal Z(t)=\sum_a b_a Z_a(t)\)，可将 (T58) 视为单张表，用统一的 \(\mathcal Z\) 归一及 \(\sum\theta_a\le B_*\)，得相同指数的 \(\mathcal L_{\log\mathcal Z}\) 下端。为明确，令 \(f_i^a\) 中的两份 \(\nu\) 改为合并概率 \(b_a e^{-tE_i^a}/\mathcal Z(t)\) 与 \(b_a e^{-RE_i^a}/\mathcal Z(R)\)，比值的两端在同一 \(a\)，恒等式仍成立。(T58) 此时最后的二次项变为 \((\sum\theta_a)2(1-e^{-\mathcal L_{\log\mathcal Z}/2})\)。故 (T61) 左边可换成 \(B_*\mathcal L_{\log\mathcal Z}(t,R)\)。当 \(t=R-h\) 时，凸性给 \(\mathcal L_{\log\mathcal Z}\le\log\mathcal Z(R-h)+\log\mathcal Z(R+h)-2\log\mathcal Z(R)\)。

## 5　能得到的共同隙

若在任一合格的原盒子列上，各盒任意细的原格给 (T59) 左边或适用 (T60) 的外尾至多 \(e^{-gR+o(R)}\)，所有支撑相均有 \(\Delta_\xi\ge g\)。对 (T61) 或合并版本，先除以 \(\min(1,(R-t)^2)\)，\(t\to\infty\) 时上端取 \(e^{-gt+o(t)}\) 即可。理由为若有某相违反，就能先取严格小于 \(g\) 的 \(g_1\)，用 (T57)–(T61) 反证。具体允许取
\[
    \mathcal Z(t)=|\mathcal C|^{-3}\sum_{m,e} Z_{m,e}(td),
\]
这正是第 64 轮的 \(\lambda=0\)，也允许只取 \(\operatorname{Tr}(T^{td}E_{\rm el})\) 或 \(\operatorname{Tr}K^{td}\)。本页没有给这些纯扇区的指数上端。改善在于检验时可以丢掉所有普通非中性态的绝对能量，或者通过 (T52) 反向丢掉普通中性态，且都允许去掉不同保留扇区之间的能量差。
