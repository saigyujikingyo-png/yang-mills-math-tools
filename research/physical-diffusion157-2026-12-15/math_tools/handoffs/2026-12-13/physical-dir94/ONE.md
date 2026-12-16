# 只检一个预定非零时间字符即可截住静态端

这里保留 [LIFT](LIFT.md) 的普通原格和物理低窗假设，把“许多非零时间字符”加强到**每一个预定的非零时间字符**。第一种代价是把正端与零端之间的分界再下移。若已经用局部方法排除了可见中间谱，第二种形式只要求另检第一时间字符。两种结论都不限制全场的静态重数。

## 1　二选一结论

记 \(0<\eta\le\min(1,\lambda^2)\)，\(1\le K<N/2\)，\(D_K=R+K/R\)。若某支撑相在 \((0,\lambda)\) 有正谱，则有 \(c>0\)，在所有充分大原盒、各盒所有充分细的原格上，下列两项至少有一项成立，
\[
 \begin{split}
 &\|{\bf1}_{(c\eta/D_K^2,\lambda^2]}(Y) f\|_2^2\ge c,\\
 &\text{对每个 }1\le |k|\le K,\quad n_k([0,\eta])\ge cR^3
   \quad\text{且存在 }h_k\text{ 满足}\\
 &\hspace{14mm}{\cal P}_k h_k=h_k,\quad |h_k|\le1,\quad
       \|h_k\|_2^2\ge c,\quad
       {\cal E}(h_k)\le(\eta/2)\|h_k\|_2^2 .
 \end{split}                                                       \tag{D89}
\]
\(f\) 是 (D81) 那一份真实局部差词，\(h_k\) 规范不变。第一行自动给
\(n((c\eta/D_K^2,\lambda^2])\ge c'R^4\)，由 (D83)。在第二行，连通群可按 (D80) 把每个非零字符上的秩下端送至相对曲率。若取 \(K=\lfloor R^2\rfloor\)，充分细时在范围内，于是要么在高于 \(c\eta/R^2\) 的原扩散窗有四体积个正方向，要么在 \(\eta\) 以下有至少 \(cR^5\) 个非零时间字符方向，并且不是只由稀有构形支撑的零端。

## 2　由单位速度得到一段连续的有效整数频率

固定 \(0<\lambda_0<\lambda\)，取 [SPEED (11)](../physical-speed94/SPEED.md) 在这两个阈值下的连续截断 \(\chi\)。设 \(d_l\) 是 \(la\) 至零的物理圆距，取固定 \(w\) 大于 \(f\) 的时间支架宽度加二。令
\[
 \begin{split}
  M_l(x)&=\chi(x)
      \frac{\cos((d_l-w)_+\sqrt{x-\lambda_0^2})}
           {\cosh((d_l-w)_+\lambda_0)},\\
  B_l&=\langle f,\tau_{la}M_l(Y) f\rangle,\qquad
  b_p=N^{-1}\sum_l e^{-2\pi i p l/N}B_l .
 \end{split}
\]
负根按双曲余弦读。\(B_l\) 实且偶。由 (D82) 和速度式有
\[
        |B_l|\le C(1+d_l)^{-6},\qquad
        |b_p|\le C/R,\qquad |b_{p+1}-b_p|\le C/R^2 .               \tag{D90}
\]
确实在 \(d_l>w\) 时，普通配对减 \(B_l\) 在细化中的上端为相应的 \(\operatorname{sech}\)。可在每个固定 \(R\) 上加 \(R^{-6}\) 余量令它对全部 \(l\) 同时成立。若不行，取失败的 \(l\) 使 \(d_l\) 收敛，乘子在紧支撑上一致收敛，实际支架有严格分隔余量，正可用速度式。若 \(d_l\to w\) 直接用幅界即可。末两式对 \(l\) 求和，差分再用 \(2\pi d_l/R\)。

置 \(j=\lceil A D_K^2/\eta\rceil\)，\(F=(1+Y)^{-j} f,\ u_p={\cal P}_pF,\ a_p=\|u_p\|^2\)。\(A\) 是之后选的固定大常数。若第一行不成立，只要常数 \(c\) 足够小，就有
\[
                         \sum_{p\bmod N}|a_p-b_p|\le\epsilon       \tag{D91}
\]
对任意预定小正数 \(\epsilon\) 成立。下面证明这个**求和误差**，避免以逐点小量乘以 \(N\)。

对格上序列 \(m_l\) 写 \(\|m\|_{\cal F}\) 为其上述归一离散 Fourier 系数的绝对和。标量乘子满足
\[
  \sup_{x\ge0}\|M_\bullet(x)\|_{\cal F}\le C,\qquad
  \|M_\bullet(x)-1\|_{\cal F}\le C R x
                              \quad(0\le x\le\lambda_0^2/2).        \tag{D92}
\]
证明可先在连续圆上作，再等距采样。绝对收敛的连续 Fourier 级数采样后按模 \(N\) 合并，绝对和不增加。写 \(t=(d-w)_+\)。小 \(x\) 时置 \(\alpha=\lambda_0-\sqrt{\lambda_0^2-x}\le Cx\)，此时 \(\chi=1\)，乘子是
\[
    e^{-\alpha t}\left(1+
       \frac{e^{-2(\lambda_0-\alpha)t}-e^{-2\lambda_0t}}
                         {1+e^{-2\lambda_0t}}\right).
\]
括号中分式及前两阶导数的模至多 \(C\alpha(1+t)e^{-c_0t}\)，由对 \(\alpha\) 作一次中值估计。故圆周上乘子的积分绝对值上端为 \(C\min(R,1/\alpha)\)，一阶导数的总变差至多 \(C\alpha\)，包括对径缝的导数跳跃。零点 \(\alpha=0\) 直接读常数。对其它 \(x\le\lambda^2\)，乘子和前两阶导数在 \(t>0\) 上有统一指数衰减，以上两个界可用 \(\alpha=1\) 的形式。超过上端时乘子为零。两次分部给非零 Fourier 系数上端
\[
             C\min\{1,\,(R\alpha)^{-1},\,R\alpha/p^2\}.
\]
求和即第一式。减去一时零系数另用一致差 \(CR\alpha\)，其余直接求和 \(CR\alpha/p^2\)，得第二式。

现在对每个 \(p\) 取正测度 \(\nu_p(dx)=\langle {\cal P}_p f,{\bf1}_{dx}(Y){\cal P}_p f\rangle\)。\(B_l\) 是各 \(M_l\) 对 \(\nu_p\) 积分再乘相应字符求和。给 \(a_p\) 用同一式，只把 \(M_l\) 换为与 \(l\) 无关的 \((1+x)^{-2j}\)。乘字符不改变 \({\cal F}\) 范数。置 \(\delta=c\eta/D_K^2\)，由 (D92) 和 \(1-(1+x)^{-2j}\le2jx\)，
\[
  \sum_p|a_p-b_p|
    \le C(R+j)\delta+C\|{\bf1}_{(\delta,\lambda^2]}(Y)f\|^2
                            +(1+\lambda^2)^{-2j}.
\]
这就给 (D91)。最后一项用大盒，前两项用选定 \(A\) 后充分小的 \(c\)。这一小量对同盒内任意 \(K,\eta\) 有效。

## 3　两份互素字符在同一场上出现

如 (D84)，有至少 \(c_1 R\) 个 \(p\in[c_1R,C_1R]\) 满足 \(a_p\ge c_1/R\)，因为 \(j\delta\le1\)，(D81) 的质量保留。由 (D91) 至少一处 \(b_p\ge c_1/(2R)\)。再用 (D90)，有一段长至少 \(c_2R\) 的连续整数区间，位于 \([c_2 R,C_2 R]\) 内，满足 \(b_p\ge c_2/R\)。在其中删去
\(a_p<c_2/(2R)\) 或 \({\cal E}(u_p)>B/(jR)\) 的点。共删至多
\((2\epsilon/c_2+1/B)R\) 个。由 [MOMENT (D86)](MOMENT.md)，所有剩余点都有共同的
\[
                  \Pr\{|u_p|\ge t_0/\sqrt R\}\ge p_0>0
\]
其中 \(t_0,p_0\) 不依赖 \(B\)。

取固定整数 \(m>2/p_0^2\)，\(Q=m!\)。在该区间中，依次从同余 \(1\bmod Q\) 的点中取每 \(m\) 个为一组。每组任意两数互素，因为公因数的素因子必整除 \(Q\) 或两者相隔的步数，但每个数均与 \(Q\) 互素。组数至少 \(c_2R/(2mQ)\)。先要求 \(\epsilon\) 足够小和 \(B\) 足够大使删点数小于组数，就有完整的一组。各个大幅事件的概率至少 \(p_0\)。把它们的指示量相加，对平方用 Jensen，去掉至多 \(m\) 个对角贡献，得其中某一对 \(r,s\) 的共同事件概率至少 \(p_0^2/2\)。这一步不假设两个字符统计独立。

## 4　合成指定的动量而保留三体积个方向

给 \(1\le |k|\le K\)，由 \(r,s\) 互素，取整数 \(\alpha r+\beta s=k\)，先取 \(|\alpha|\le s\) 再解另一数，得
\[
                         |\alpha|+|\beta|\le C_3 D_K .
\]
定义 \(z^{[l]}=z^l\) 若 \(l\ge0\)，负指数时用 \(\bar z^{-l}\)。取
\[
 h_k=\left(\frac{u_r}{\max(|u_r|,t_0/\sqrt R)}\right)^{[\alpha]}
     \left(\frac{u_s}{\max(|u_s|,t_0/\sqrt R)}\right)^{[\beta]} .
\]
其幅度在共同事件上等于一，故二范数平方有共同正下端，时间字符恰为 \(k\)。
\[
              {\cal E}(h_k)\le C R D_K^2
                          ({\cal E}(u_r)+{\cal E}(u_s))
                                \le C' B D_K^2/j .
\]
选固定充分大的 \(A\) 后可得 (D89) 的单输入结论。所有常数的顺序为先从 (D81) 与 (D90) 取固定区间余量，再由四阶矩选 \(m,Q\)，继而取 \(\epsilon,B\)，再取 \(A\)，最后缩小 \(c\)。没有让 \(c_1,c_2,t_0,p_0\) 随 \(A\) 缩小。

秩结论另用空间平移。令 \(v,w\) 为两份字符的全部 \(M=R^3\) 个物理整数空间平移组成的向量。构造
\[
 \Psi(v,w)=\min(\|v\|,\|w\|)
     \left(\frac{v}{\|v\|}\right)^{\otimes[\alpha]}
       \otimes\left(\frac{w}{\|w\|}\right)^{\otimes[\beta]} .
\]
负号仍表示取共轭张量幂，零次幂为标量一。任一输入为零时取零。此映射 Lipschitz 常数至多 \(C(1+|\alpha|+|\beta|)\)，直接微分两个单位向量，分母被最小范数吸收。也可在两点作望远镜，利用
\(\min(\|v\|,\|\tilde v\|)\|v/\|v\|-\tilde v/\|\tilde v\|\|\le2\|v-\tilde v\|\)。
每个坐标都有时间字符 \(k\)，且
\[
 \begin{aligned}
 E\|\Psi\|^2&\ge\sum_x E\min(|u_{r,x}|^2,|u_{s,x}|^2)\ge c' M/R,\\
 \sum_i{\cal E}(\Psi_i)&\le C B D_K^2 M/(jR),\\
                \|\operatorname{Gram}(\Psi_i)\|&\le C/R .
 \end{aligned}
\]
末式从任一非零次张量抽一份向量，照 (D85) 用其外积乘恒等作上端即可。加大固定 \(A\)，在 \([0,\eta]\) 保留至少一半平方和，故投影秩至少 \(c''M\)。这证明 (D89)。

## 5　局部扩散检验可省去整份静态桥前提

假设已经在每个所用固定盒上给出 [DIFFUSION (D41)](DIFFUSION.md)，其开窗上端严格大于 \(\lambda^2\)。例如 (D34) 与相应局部权门槛就够，先不加 (D35)。给第一时间字符定义
\[
 V_{1,R,a}(\eta)=
    \sup\{\,\|h\|_2^2:\ |h|\le1,\ h\ {\rm 规范不变},\
                  {\cal P}_1 h=h,\ {\cal E}(h)\le\eta\,\}.
\]
则以下任一检验已足以替代 (D35)，仍得 \(\inf_\xi\Delta_\xi\ge\lambda\)，
\[
 \boxed{\qquad
 \begin{array}{l}
   \displaystyle\liminf_R\lim_{\eta\downarrow0}\liminf_a
                                      V_{1,R,a}(\eta)=0,\\
  \text{或}\quad
   \displaystyle\liminf_R R^{-3}\lim_{\eta\downarrow0}\liminf_a
                                      n_1([0,\eta])=0 .
 \end{array}\qquad}                                                \tag{D93}
\]
\(a,R\) 限于给出 (D41) 的同一提取。第一字符可换成任意非零 \(k_R\)，每个固定盒先固定该整数。理由是，反设物理低窗，固定 \(R,\eta,K\) 后 (D89) 第一行的区间已是 (D41) 内的正紧窗，故充分细时只能有第二行，且其下端对 \(R,\eta,K\) 一致。两项 (D93) 都不可能成立。将 \(\lambda\) 增至局部开窗平方根即得到原数值。这里仅要求正投影在该子列没有可见质量，不把原热迹的上端误当成配置扩散热迹的上端。

还可以放弃 (D34) 本身，直接在 (D89) 第一行用 (D83) 的中间谱计数。若
\[
 \lim_{\delta\downarrow0}\limsup_a R^{-4} n((\delta,\lambda^2])=o_R(1)
\]
且 (D93) 在同一列成立，仍有相同结论。这个分别处理正中间谱和一个非零时间字符的检验，允许任意多的纯静态零端方向。上述检验尚未在十月生产尾上算出足够小的上端。
