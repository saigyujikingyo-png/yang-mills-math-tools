# 原片逐层检验与层权的闭式最优解

接 [NS3–19、31–34](CAPACITY.md)。回到四维原格。带数 \(m\) 固定，半径 \(i,\ldots,o\) 是实际整数，\(n=o-i\asymp_m L\)。不用 [NS20–30](MODEL.md) 的有限模型作输入。最后给出一个比总票数更细的必要条件。若对数阶在某子列仍然达到，信息损失必须在**同一告警事件、同一原号**下逐层发生，不能仅集中在某条随阈值移动的切口上。

## 1　逐层真实表

固定 \(\delta_j\le1\) 的原号及 NS5 的任意候选表 \(f\)。第 \(h\) 带和外字 \(c\) 如 NS9。记 \(u(t)=\min(t,1-t)\)，\(I=[\varepsilon_j,1-\varepsilon_j]\)，逐层读取
\[
 \begin{split}
 D_{hd,c}(t)&=X E\,{\bf1}_{b_{-h,j}=c}
       [(P_{d,hj}-t)_+-(P_{d+1,hj}-t)_+],\\
 A_{hd}(t)&=\sum_c M_h(f,c)^2 D_{hd,c}(t),\qquad
 D_{hd,c}\ge0,\quad\sum_{d=i}^{o-1}D_{hd,c}=D_{hj,c}.             \tag{NS40}
 \end{split}
\]
\(d\) 为层，不是 NS7 的短带宽度。条件概率只用两张真空间片，外字事件仍用相同的短号。对每个 \(h,t\) 求严格正的 \(\tau\) 使
\[
 \sum_d(\tau-A_{hd}(t))_+=u(t)\delta_j^q,\qquad
 B_{hd}(t)=\max\{A_{hd}(t),\tau\}.
                                                                    \tag{NS41}
\]
左边过最小项后严格递增，故只需排序分段求根。记
\[
 \begin{split}
 K_{hj}(f)&= l_j n^2
       \left(\sum_d\int_I \frac{dt}{B_{hd}(t)}\right)^{-1},\\
 K_j&=\min_f\sum_h K_{hj}(f)\le C_j^\circ\le C_j\le B_j+m\delta_j^q .
 \end{split}                                                       \tag{NS42}
\]
这里 \(K_j\) 是标量费用，与扫描算子无关。\(B_{hd}\) 也仅在本页表示修正后的层费用。\(B_{hd}(t)\ge u(t)\delta_j^q/n\)，固定格上一切优化分母有正下端，且按表连续。NS11 首个上端、NS19 首个下端和 NS33 的 \(H_J\) 均可改用 \(K_j\)。尤其
\[
 \boxed{\quad
   \mathcal M_R\le C_{m,q}\left[\frac{1}{Rd_*}
          +\sum_{\delta_j\le d_*}\frac{K_j}{l_j}\right]
           \qquad(0<d_*\le1).
 \quad}                                                           \tag{NS43}
\]

## 2　为什么是这个修正

仍用 NS35 的记法，但以原 Wilson 桥代入，\(\beta'\) 换为原 \(\beta\)。任取非负有界函数 \(g_d(t)\) 支持于 \(I\)，且 \(\sum_d\int_I g_d=1\)。省略 \(h,j\)。设 \(\lambda_d=\int_I g_d\)，正权的 \(\psi_d\) 取从零到一、导数 \(g_d/\lambda_d\) 的原函数，零权层可用任一这样的台阶。令
\[
 x_{hj}=\sum_d\lambda_d E_{\theta_{\rm bridge},N_{\rm G}\mid U}
                  \psi_d(\pi^d_{hj}) .
\]
NS34 前的误判期望、给两端片后的上端及 NS14 仍成立，因这些比较逐层一致且每层的桥位于同一对远端片之内。外权 \(Y=|\partial_h\widetilde f(x)|^2\) 不读本带。用 NS16 将它按主项与非负余项 \(Y'\) 上控，\(XE Y'\le C_{m,q}\delta_j^q\)。对每层用 NS1，\(D_{Y',d}\) 表示那一步的带权铰链差。虽然每步单独有界，关键是同一个余项满足
\[
         X\sum_d D_{Y',d}(t)\le C_{m,q} u(t)\delta_j^q .
\]
因此先按每根原边的有界层入射付费，随后在各层余量之和上提出最大斜率，得到
\[
 XL^2 E\,Y|{\cal D}x_{hj}|^2
  \le C_{m,q}n^2\int_I
    \left[\sum_d A_{hd}(t)g_d(t)^2+
                        u(t)\delta_j^q\max_d g_d(t)^2\right]dt .
                                                                    \tag{NS44}
\]
这里 \(L^2\asymp_m n^2\)。若误把每层的余量单独用整段费用上控，会多付一个 \(n\)。没有把随机符号的逐场差当作非负量。

NS44 右边括号的积分有**精确下确界**，不宣称它等于原能量。由 NS41，括号至少为 \(\sum B_{hd} g_d^2\)。Cauchy 给积分下端 \((\sum_d\int_I B_{hd}^{-1})^{-1}\)。取
\[
       g_d(t)=\frac{B_{hd}(t)^{-1}}
                       {\sum_l\int_I B_{hl}(v)^{-1}dv}
                             \quad(t\in I)                         \tag{NS45}
\]
时，两处都取等。确实，收到正补量的层恰在 \(B_{hd}=\tau\) 的最高斜率集合内。这说明 NS42 的公式。如把所有 \(g_d\) 限成相同函数，则取 NS31 斜率的 \(1/n\)，给 \(K_j\le C_j^\circ\)。即使每带的最优权都不同，误判余量对其他带的权一致，故可以同时选取。将 NS44–45 按带求和，再按 NS34 和其后的平台论证，即得 NS43 和同批坐标的结论。

## 3　多少切口必须丢失信息

在 \(I\) 上取概率测度 \(d\omega_j=dt/(2l_j u(t))\)。给 \(0<\nu<1\)、\(e>0\) 和一张候选表 \(f\)，记
\[
 \mathcal T_{hj}(\nu,e;f)
   =\left\{t:\ \#\{d:A_{hd}(t)\le e\,u(t)\delta_j/n\}\ge\nu n\right\}.
\]
若 \(\omega_j(\mathcal T_{hj})>0\)，有
\[
 \boxed{\quad K_{hj}(f)\le
    \frac{\delta_j}{2\omega_j(\mathcal T_{hj})}
               \left(\frac e\nu+\frac{\delta_j^{q-1}}{\nu^2}\right).
 \quad}                                                           \tag{NS46}
\]
证明直接在 NS44 的括号取一份候选。每个 \(t\in\mathcal T_{hj}\) 把总斜率 \(1/(2l_j u(t)\omega_j(\mathcal T_{hj}))\) 均分给该处的低值层，其余斜率置零。各层代入后把积分乘 \(l_j n^2\)，得 NS46。层集可以随阈值变动，系数和斜率都是原律积分后预先决定的函数。

例如固定 \(m=21,r=5,q=2\)，给 \(\delta_j\le X^{-1/2}\) 的每个号选多数票 \(f={\bf1}_{|b|_1\ge11}\)。此时 NS40 的 \(A_{hd}\) 正好是
\[
 X E\,{\bf1}_{6\le\sum_{l\ne h} b_{lj}\le14}
               [(P_{d,hj}-t)_+-(P_{d+1,hj}-t)_+] .
\]
若每带、每个这样的号都有固定 \(\nu,\alpha>0\) 使
\(\omega_j(\mathcal T_{hj}(\nu,X^{-1/2};f))\ge\alpha\)，
则 NS43 在 \(d_*=X^{-1/2},R=X\) 给 \(p_*=O(X^{-1/2})\)。即使总分票率仍为 \(1/X\) 阶，只要每个号都有一批层在一批阈值上损失足够小，也能触发。更一般地，\(e=o(1)\) 给 \(p_*=o(1/\log X)\)，此时可让不满足条件的号的 \(\delta_j\) 之和为 \(o(1)\)。

**必要条件。** 若沿子列 \(p_*\ge c_0/\log X\)，则存在 \(D,c,c'>0\) 及同一批原号 \(\mathcal J_*\)，使
\[
 \boxed{\quad
   |\mathcal J_*|\ge cX/\log X,\qquad
   j\in\mathcal J_*\ \Longrightarrow\
         \delta_j\le D\log X/X,\quad K_j\ge c'\delta_j .
 \quad}                                                           \tag{NS47}
\]
事实上 NS43 用 \(d_*=D\log X/X\) 及充分大固定 \(D\) 给 \(\sum_{\delta_j\le d_*}K_j\ge c_1\)。按 NS4 删去 \(K_j<c'\delta_j\) 的号，取 \(c'\) 足够小后总和仍有固定正下端。再用 \(K_j\le C_m\delta_j\) 计数。

对这批号中的每个号、**每一张**候选表 \(f\)，存在同一带 \(h=h(j,f)\) 使 \(K_{hj}(f)\ge c'\delta_j/m\)。任取预定 \(0<\nu,\alpha<1\)，取 \(e=c'\nu\alpha/(2m)\)。由 NS46，在充分晚的原列上，除 \(\omega_j\) 质量至多 \(\alpha\) 的阈值外，至少 \((1-\nu)n\) 个实际层同时有
\[
                A_{hd}(t)>e\,u(t)\delta_j/n .
\]
其中 \(h\) 可先定，不随阈值和层变化。层集可随阈值变。若只用多数票，按 \(m\) 个可能带再筛一次，可保留固定比例原号共用一个 \(h\)。这是同号、同一外字集合下的逐层必要条件。阈值例外率按两端的对数权读取，并不等于普通 Lebesgue 长度。这里没有给出真实原列上 NS47 成立或失败的断言。[NS35–39](LAYERS.md) 核对只用这一类逐层桥上端可能遇到的障碍。
