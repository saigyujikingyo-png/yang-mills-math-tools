# 多项式支撑、指数准度和原临界锐常数可以并存

给定 \(1\le A\le2\)，令 \(d=1/A\)，
\[
       P=2\pi k/T,\qquad \gamma=\pi d/(2\log T),\qquad
       M=E\cosh(\gamma\min(|P|,T)).
\]
下面逐整数 \(T\to\infty\) 造有限正整数副本，同一能级 \(\mu=-b_ET\)、两横零，\(b_E>0\) 固定。各自的热概率都满足
\[
 \begin{gathered}
 |k|\le C T^2\log T,\quad
 p\{|k|\ge K\}\le C\min(1,T^2/K),\quad
 \sum_k p(k)^\alpha\le C_\alpha T^{2(1-\alpha)}
                      \quad(1/2<\alpha<1),\\
 \Phi(s)=E e^{isP}\ge0\quad(s\in\mathbb R),\qquad
 \sup_{\operatorname{dist}(s,T\mathbb Z)\ge d}\Phi(s)\le e^{-\sigma T},\\
 \boxed{\qquad
             (\log\log T)^2\log M\longrightarrow \pi^4/8 .
       \qquad}
 \end{gathered}                                                    \tag{SA20}
\]
\(\sigma>0\) 与 \(T\) 无关。这包括 V1 的全部非平凡节点，乘 \(e^{iu\mu}\) 后的模也相同。可指定时间一的总热迹为 \((1+o(1))e^{aT}\)，任意 \(a>0\)。有限支撑只比二次门槛多一个对数。故从这里列出的条件不能推出 (SA18) 中删除 \(W\) 后的结论，甚至不能在原临界得到离一的固定矩余量。本例没有四维 Wilson 同史、全形状剪切与换轴、增长截面能量锥或真实负能级分布。

## 1　先留出渐小的缝

取 \(\delta=d/\log T, d'=d-\delta\)。按 [V7–12](Example.md) 在 \(d'\) 上取 \(H=T\) 及上述**原** \(\gamma\)。其小参数为
\[
 \Lambda'=\gamma T e^{-\pi d'/(2\gamma)}=e\gamma,\quad
 D'=d'-(2\gamma/\pi)\log(\gamma T)
         =(2\gamma/\pi)(\log(1/\gamma)-1).
\]
\(d'\) 在固定正紧段，V10 取 \(q=4 e\gamma\)，
\(y=(\gamma/\pi)\log(1/q)\asymp (\log\log T)/\log T\)，
\(\epsilon=\gamma/y\to0\)。原证明对这些参数一致，因 V11–12 在缩放后只用 \(\epsilon\le1\) 和 \(T\gg1/\gamma\)。为便于核对，取实偶非负函数
\[
 g(s)=\mathbf1_{|s|\le d'/2}
 \frac{\sqrt{\cos^2(\pi s/(2y))+4\epsilon^2}\,e^{-q\cosh(\pi s/\gamma)}}
      {(1+e^{(s-y)/\gamma})(1+e^{(-s-y)/\gamma})},
 \qquad p'(k)=\frac{|\widehat g(P)|^2}{T\|g\|_2^2}.
\]
由周期自相关，\(p'\) 是概率，\(\Phi'\) 实轴非负，在距周期格至少 \(d'\) 处为零。V12 给
\[
  M'-1\le 2\sinh^2(\pi\epsilon/4)+O(\epsilon^{5/2}),\qquad
   \limsup (\log\log T)^2(M'-1)\le\pi^4/8 .                       \tag{SA21}
\]
这里 \(M'\) 按 \(p'\) 读。

还需在远尾给 CH1。实轴平方根因子上端固定，导数模至多 \(\pi/(2y)\)。余下两因子的积在正半轴单调不增、在零点至多一，包括截断跳跃。故 \(g\) 的总变差至多 \(C/y\)。由 V11 有 \(\|g\|_2^2\ge cy\)。分部积分给
\[
       p'(k)\le CT/(y^3 k^2)\quad(k\ne0),\qquad
       p'(|k|\ge K)\le C T(\log T)^3/K .                           \tag{SA22}
\]
这已强于所需的二次热尾。

## 2　用 \(T\) 次均匀卷积收窄频谱

令 \(g_0\) 为 \(g\) 在实轴上与 \(T\) 份 \([-\delta/(2T),\delta/(2T)]\) 的均匀概率密度作卷积。\(g_0\ge0\)，支撑包含于 \([-d/2,d/2]\)。其周期自相关仍非负且在距周期格至少 \(d\) 时为零。相应的正概率为
\[
     p_0(k)=p'(k)w(P)/Z_w,\qquad
     w(P)=\operatorname{sinc}^{2T}(\delta P/(2T)),\quad
     Z_w=E_{p'}w .
\]
由 (SA21)，\(p'(|P|>1/\gamma)=o(1)\)，因为 \(1/\gamma<T\)，该区间 \(\cosh(\gamma P_T)-1\ge\cosh(1)-1\)。在余下区间
\[
       |\delta P/(2T)|\le1/(\pi T),\qquad
       w(P)\ge1-O(1/T)
\]
用 \(\sin u/u\ge1-u^2/6\) 即可。故 \(Z_w=1-o(1)\)。对非负的 \(\cosh-1\) 用 \(w\le1\) 得 \(M_0-1\le (1+o(1))(M'-1)\)，同时保留 (SA22)。

在 \(|P|>4T/\delta\) 有 \(w(P)\le4^{-T}\)。将这段质量全部移到 \(k=0\)，损失质量至多 \(2\cdot4^{-T}\)，实角余弦和只增且增幅至多两倍移回质量。\(M-1\) 只减。余下整数满足 \(|k|\le2T^2/(\pi\delta)\)。

## 3　整数副本及反查范围

取 \(\mathcal N=\lceil e^{(a+b_E)T}\rceil\)。将每个剩余格子的 \(\mathcal N\) 倍概率下取整，再把缺数全放回零。所移概率至多 \(O(T^2\log T/\mathcal N)\)，仍保反射，\(M-1\) 和每个正门槛尾都只减。实角上端留某个固定 \(\sigma>0\)。由 [V6](Strip.md) 的下端和 (SA21) 的上端即有 (SA20) 的极限。\(\alpha\) 和按 \(2^j T^2\) 的一维壳层与 (SA22) 相乘求和，几何比为 \(2^{1-2\alpha}<1\)。

这些副本读取了原 \(d\) 的尖锐常数，又把 [V15](Example.md) 中固定的速度上限换成 \(O(\log T)\)。若要求 \(|k|\le v T^2\) 且 \(v<A^2\)，(SA2) 对这种实角非负律会迫使临界对数有幂次增长，因而与 (SA20) 矛盾。本例未决定某个更大的固定 \(v\) 是否可行。各副本的 \(\mu\) 相同，因而它直接不满足 #302 L1 的宽一反集中。没有据此构造原格物理反例。

## 4　可选的宽一反集中版本

若还要求**每个固定正紧热时段**的单位宽能窗质量至多 \(C/\sqrt T\)，可以在不改 (SA20) 的情况下加入。取固定 \(0<\xi<1\)，使 \(\xi\log 2<(a+b_E)/2\)，令 \(n_T=\lfloor\xi T\rfloor\)，\(Y_j=b_ET+j\) 对 \(0\le j\le n_T\)，\(\mu_j=-Y_j\)。每层分别取
\[
                \mathcal N_j=\left\lceil e^{aT+Y_j}2^{-n_T}
                                   {n_T\choose j}\right\rceil
\]
并照 §3 对同一份移尾后的动量律舍入。括号内至少 \(e^{(a+b_E)T/2}\)，故相对取整误差逐层一致指数小。每层实角函数非负，节点上端和临界矩上端也一致。任一热时先逐层取模再作热权平均，乘各自能量相位不损节点上端。由 V6 和上端再得 (SA20)。

时长 \(x\) 下，忽略一致指数小的相对误差，能层指标 \(j\) 服从参数 \(n_T\) 和 \(p=e^{1-x}/(1+e^{1-x})\) 的二项律。任一正紧热时段上 \(p(1-p)\) 有正下端。沿实角 Fourier 反演，因
\[
 |1-p+p e^{it}|^{n_T}
       =(1-4p(1-p)\sin^2(t/2))^{n_T/2}
       \le e^{-c n_Tt^2}\qquad(|t|\le\pi),
\]
任一单层质量至多 \(C/\sqrt T\)。闭单位窗最多含两层，这给所需的反集中上端。时间一的总热迹仍为 \((1+o(1))e^{aT}\)。这个版本也没有同史四轴换基或真实 Wilson 动力学。
