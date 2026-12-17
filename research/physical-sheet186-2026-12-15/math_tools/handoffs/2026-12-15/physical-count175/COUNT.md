# 正偏移根与连续漏报的三项检验

2026-12-17。这里检验的是辅助换号下端是否饱和。物理传递负责判别换号的形状，辅助时间不作物理时间使用。

## 1　同一历史和同一份标签

沿 [EC1–4](../physical-echo174/SETUP.md) 的普通 S1 无界支和原尾假设。即在 \(u_n(4,8,32)\) 的原表上
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X[K_n(1)K_n(3)/K_n(2)^2-1]=O(1).
 \tag{PC1}
\]
保持 [共同输入](../physical-stride168/INPUT.md) 的基本 \(SU(2)\) 正边概率 Haar、单位三球、完整 Gauss 热迹、指定相与先后限序。原工作圆四边 \(La_{\rm lat}=16u_n,\ 8\mid L\)。每个有限前缀先把物理几何定好，再按原外盒和细化取足精度，最后增长层号。取 \(L\ge X^4\) 只为使整数余弧无害。以下一周记成 1。首根归零的物理传递为 \(T_t\)，平移
\[
 c=\log{\operatorname{Tr}T_1\over\operatorname{Tr}T_2}\ge0,\quad
 W_t=e^{ct}T_t,\quad W_t e_i=e^{t\lambda_i}e_i,\qquad
 \lambda_i=c-16u_n E_i\le c=O(1).
 \tag{PC2}
\]
只写非零根，真空也计入。所有插入核用原格整步。\(W_0=I\)。在用到的各个固定正长附近，EC2 给
\(\operatorname{Tr}W_t=X+O(1),\ \|W_t-W_{t'}\|_{\rm HS}\le C\)。
下文写 \(X_c=\operatorname{Tr}W_1\)。空间平移平均为 \(P_0\)。

使用 [EC66–69](../physical-echo174/SHORT.md) 的同一短胞。取 \(b=\lfloor L/256\rfloor,\ \sigma=b/L,\ d=4\sigma,\ s=4d\)。每个胞只读第 \(b,3b\) 步的两片，原 EC4 对称硬号在空间平移中取众数，同票取小，记为 \(a^\sharp\)。四胞均报 \(j\) 才算一组成功。相应胞、成功组和失败组的插入核为
\[
 H_j=W_\sigma(W_{2\sigma}\circ{\bf1}_{a^\sharp=j})W_\sigma,
 \qquad M_j=H_j^4,\qquad D_j=W_s-M_j .
 \tag{PC3}
\]
三者对称且逐点非负。\(M_j\) 又是半正定，\(D_j\) 不必如此。失败包括报了别的号和未达一致。保留真时间键。各组间只需通常的端片分解。

固定任意小的 \(\omega>0\)。按 EC67、EC17 筛出 \(J\)，至多删去 \(\omega X\) 个号。可在此预算内再筛 \(v_j\le C_\omega/X\)，其中
\(v_j=\operatorname{Var}_{f_j}(W_{1/2})\) 是在单位向量 \(f_j\) 的谱律中取的方差。以后常数允许依赖这个固定精度。对 \(j\in J\)，\(H_j\) 的简单正主根 \(\nu_j\) 有非负单位主向量 \(f_j=P_0 f_j\)。令 \(P_j=f_j f_j^*,\ \theta_j=\nu_j^4,\ \Phi z=\sum_{j\in J}z_j f_j\)，则
\[
 \begin{split}
 M_j&=\theta_jP_j+R_j,\quad R_j\succeq0,\quad R_j f_j=0,\quad
        \operatorname{Tr}R_j\le C/X^2,\qquad
 \Phi\Phi^*\preceq C P_0 W_{2\sigma},\\
 |\theta_j-1|+\|(W_t-I)f_j\|&\le C/\sqrt X.
 \end{split}\tag{PC4}
\]
第一行用 EC67 对次根四次方求和，第二行仅指固定正长，用 EC18。特别 \(\|\Phi\|\le C\)。同一 \(W_s\) 的谱定理还给
\[
 a_j=\langle f_j,W_s f_j\rangle,\qquad b_j=(W_s-a_j)f_j,\quad
  C^{-1}v_j\le\|b_j\|^2\le C v_j .
 \tag{PC5}
\]
上端用 EC18，下端用 \(x\mapsto x^{1/(2s)}\) 在有界正区间到零的统一 Lipschitz 界，对两份独立谱样本用方差公式。

## 2　真正的一阶小量和原圈事件

EC68 的对角项在这批号上其实有
\[
        0\le l_j=\langle f_j,D_j f_j\rangle=a_j-\theta_j\le C/X .
 \tag{PC6}
\]
下端用逐点非负。令 \(g=1/2-s,\ e=(W_g-I)f_j\)。EC68 起首的同圈错号迹及 PC4 给
\(\langle W_g f_j,D_j W_g f_j\rangle\le C/X\)。
按 PC4、PC5 已有 \(\|D_j f_j\|\le C/\sqrt X\)。展开差值只付
\(2\|e\|\|D_j f_j\|+\|D_j\|\|e\|^2\le C/X\)。
这一步同时使用了两侧同号方向，单用算子范数会差一阶。

沿整圆连续排 16 组共 64 胞，将 \(L-256b\) 步短余弧放在最后。指定开头 \(k\) 组失败且其余全部成功，令其概率乘 \(X_c\) 为
\[
       P_{j,k}= \operatorname{Tr}(D_j^k M_j^{16-k} W_\delta),
       \qquad \delta=1-16s,\quad 1\le k\le15 .
 \tag{PC7}
\]
位置事先给定。短余弧也可插在任意两组间。以 PC4 换每个成功组，至少一个成功组使迹有意义。含任一 \(R_j\) 的项用迹范数至多 \(C/X^2\)。移除短余弧可在相邻首个成功组向外用
\(\|(W_\delta-I)f_j\|\le C\delta\)，由 PC4 中 \(\Phi\Phi^*\preceq C P_0W_{2\sigma}\) 以及
\(\sup_{\lambda\le c}e^{\sigma\lambda}|e^{\delta\lambda}-1|\le C\delta\)
得到。若余弧两侧都是失败组，则只在保留主项后用
\(D_j=W_s-\theta_j P_j-R_j\)
展开，接触余弧的 \(W_s\) 也给相同的算子范数差。故
\[
 P_{j,1}=\theta_j^{15}l_j+O(X^{-2}),\qquad
 \boxed{\ P_{j,k}=\langle b_j,W_s^{k-2} b_j\rangle+O(X^{-3/2}),
                 \quad 2\le k\le15 .\ }
 \tag{PC8}
\]
证明后式时先留 \(\theta_j^{16-k}\langle f_j,D_j^k f_j\rangle\)，在两端用
\(D_j f_j=b_j+l_j f_j\)。任一 \(l_j\) 付至多 \(C X^{-3/2}\)。从中间的幂换掉 \(D_j\) 时，首个 \(P_j\) 遇到的量满足
\[
 |\langle f_j,W_s^r b_j\rangle|
 =|\langle (W_s^r-I)f_j,b_j\rangle|\le C/X
\]
对固定 \(0\le r\le13\) 成立。另一端范数 \(O(X^{-1/2})\)。最后去掉标量幂的误差也为 \(O(X^{-3/2})\)。这里 \(b_j\) 可有符号，未当成概率密度。

若在同一圆的二元成功表中失败组分成至少两个循环段，且留有成功，则此固定模式的未归一质量至多 \(C/X^2\)。换成主项后，每个段独立贡献一个 \(\langle f_j,D_j^r f_j\rangle=O(1/X)\)。这个乘法来自核的秩一近似。没有把实际的两次失败当成独立事件。有限并和所有保留号求和后，原圆概率至多 \(C/X^2\)。

## 3　为什么正偏移不可省

取
\[
 F=X^{-1/2}\sum_{j\in J} f_j,\qquad
 B=X^{-1/2}\sum_{j\in J}D_j f_j\ge0,\qquad
 E=X^{-1/2}\sum_{j\in J}(\theta_j-1)f_j .
\]
PC4 给 \(\|F\|\le C,\ \|E\|\le C/\sqrt X\)。
\(B=(W_s-I)F-E\)，且 \(\langle F,B\rangle\ge0\)。
记 \(U_+=\langle F,(W_s-I)_+ F\rangle\)。负部二次型至多 \(U_++C/\sqrt X\)，所以
\[
 \boxed{\quad\|B\|^2\le C(U_++X^{-1/2})
                 \le C(c+X^{-1/2}).\quad}
 \tag{PC9}
\]
关键是保留逐个 \(D_j f_j\) 的符号。对任意实单位物理根 \(e_i\)，
\[
 X^{-1/2}\sum_{j\in J}|e^{s\lambda_i}-\theta_j|\,|\langle e_i,f_j\rangle|
 \le \langle |e_i|,B\rangle\le\|B\|.
 \tag{PC10}
\]
没有对 \(W_s-I\) 取逐项绝对值。一个有固定负偏移、广泛接触这批主方向的物理根，通过 PC10 迫使 PC9 右侧有正偏移贡献。即使它在不同号上的系数变号也如此。

严格地说，在任意子列上以下四种正下端等价。可再取子列时，这四个条件也可同时沿同一条子列取到。

1. 有常数 \(h,\eta>0\)，每层在任一预选实正交本征基中有一个 \(\lambda_i\ge h,\ {\bf m}_i=0\) 的成员，至少 \(\eta X\) 个 \(j\in J\) 满足
   \[
       \eta/\sqrt X\le|\langle e_i,f_j\rangle|\le 1/(\eta\sqrt X).
       \tag{PC11}
   \]
2. 放宽第一项为 \(|\lambda_i|\ge h\)，甚至允许重根内任取一个实单位向量。
3. \(\|B\|\) 有固定正下端。
4. 原圈三项差
   \[
    \boxed{\quad
     D_{\rm run}=\sum_{j\in J}(P_{j,4}-2P_{j,3}+P_{j,2})
       =\sum_{j\in J}\|(W_s-I)b_j\|^2+O(X^{-1/2})
    \quad} \tag{PC12}
   \]
   有固定正下端。

一推二直接，二推三由 PC10。三推一时用 PC9。小正偏移 \((0,h)\) 只付 \(Ch\)，其余正根数 \(\le C/h^2\)，由 EC2 的二差得。至少一条有 \(|\langle e_i,F\rangle|\ge c_h\)。按 PC4，每个
\(|e^{s\lambda_i}-1|\,|\langle e_i,f_j\rangle|\le C/\sqrt X\)。
总和及逐项上端给 PC11。这个论证也说明仅取空间零动量足够。

PC12 的恒等式由 PC8 给出。第一项推四只须在每个 \(b_j\) 中留 PC11 的谱项，因 \(|a_j-1|\le C/\sqrt X\)。反向可用如下定量上端。设 \(w_{ij}=(e^{s\lambda_i}-1)\langle e_i,f_j\rangle\)。则
\[
 \max_{i,j}|w_{ij}|\le C/\sqrt X,\qquad
   \sum_{j\in J}|w_{ij}|^2\le C\big(\|B\|+X^{-1/2}\big).
 \tag{PC13}
\]
第二式将最大值乘一范数，在 PC10 上另付 PC4 的
\(X^{-1/2}\sum_j|\langle e_i,f_j\rangle|\le C\)。
由 \((W_s-I)b_j=(W_s-I)^2 f_j-(a_j-1)(W_s-I) f_j\)，第二项的平方和是 \(O(X^{-1})\)。把第一项的平方和在 \(\lambda_i=-R\) 截断。对任意固定 \(\alpha>0\) 足够小，
\[
 \begin{split}
 \sum_j\|(W_s-I)b_j\|^2
 &\le C_\alpha e^{\alpha R}(\|B\|+X^{-1/2})
        +C e^{-\sigma_0 R}+C/X,\qquad R\ge1 ,
 \end{split}\tag{PC14}
\]
其中 \(0<\sigma_0<1/256\) 固定。对前部用 PC13 乘
\(\sum_{\lambda_i\ge-R}(e^{s\lambda_i}-1)^2\le C_\alpha e^{\alpha R}\)，尾部用 PC4 及
\(\sum_i e^{\sigma_0\lambda_i}(e^{s\lambda_i}-1)^2\le C\)。
这两个固定正时二差直接用 EC2，在需要时取整步下近似并保持固定余量。先定 \(R\) 再增长层号就有四推三。若需速率，只在谱和的实数比较中取
\(R=\max(1,\log_+(1/(\|B\|+X^{-1/2}))/(\alpha+\sigma_0))\)，并未用到趋零的新物理长度。对任意固定 \(0<\epsilon<1/2\)，
\[
 |D_{\rm run}|\le C_\epsilon(c+X^{-1/2})^{1/2-\epsilon} .
 \tag{PC15}
\]

## 4　换号下端若饱和

以原 \(A\) 在平稳辅助扩散中错号概率达到 \(1/4\) 的第一个整数时长为 \(m_A\)，\(\ell=\log X\)。
若 \(m_A\le C_0 XL^2\ell\)，取 PC4 的 \(\omega\) 足够小固定。保留号至少有 \(aX\) 个满足 \(v_j\ge a/X\)，其中 \(a>0\) 固定。确实 EC69 给
\(\|F_j-I_j\|^2\le C/X^2,\ XL^2\ell\|{\cal D}F_j\|^2\le C(v_j+X^{-2})\)。
对辅助半群用 \(0\le1-e^{-tH_0}\le tH_0\)，在 \(m_A\) 求和。删号贡献至多其原概率，余下各项至多 \(C(v_j+1/X^2)\)。因 \(v_j\le C/X\)，结论成立。PC5、PC8 随即给
\[
  c_1\le \sum_{j\in J} P_{j,2}\le C_1 .
 \tag{PC16}
\]
然后分两条路。

* 若 PC12 沿子列有固定正下端，就必须有 PC11 的**正**偏移根。这里要求同一个实际物理方向同时接触正比例号。仅有大量正负偏移的热迹没有给出这个结论。
* 若无这样的子列，则 \(D_{\rm run}\to0\)，每个 \(2\le k\le15\) 都有
  \[
       \sum_{j\in J}|P_{j,k}-P_{j,2}|
       \le C\left(\sum_j\|(W_s-I)b_j\|^2\right)^{1/2}
                    +C/\sqrt X\longrightarrow0 .
       \tag{PC17}
  \]
  用 \(W_s^{k-2}-I\) 的因式分解和一次 Cauchy 即可。特别 \(c\to0\) 时必走这一支。在同一批 \(a'X\) 个号上，各个 \(2\le k\le15\) 的原圈频率都在固定倍的 \(X^{-2}\) 内，且对每个这样的号，各长度比值一致趋一。用 PC16 前的逐号下端，在 PC17 上删去 \(o(X)\) 个异常号即可。这不涉及 \(k=1\)。

第二支还要求 \(\lim_{h\downarrow0}\liminf_X\sum_{\mathbf m_i=0,\,|\lambda_i|<h}\lambda_i^2>0\)。确实 PC14 的左端趋零，故对每个固定 \(h>0\)，在 \(|\lambda_i|\ge h\) 上的 \(b_j\) 总平方趋零。将 \(b_j\) 换成 \((W_s-I)f_j\) 时，在这个区间可直接用
\(|e^{s\lambda_i}-a_j|\ge |e^{s\lambda_i}-1|/2\)。
全空间上由方差极小性有 \(\sum\|(W_s-I)f_j\|^2\ge\sum\|b_j\|^2\)。小区间按 PC4 求和即得。于是 [EC60–61](../physical-echo174/ROOTS.md) 的正负小偏移必要条件保留。以上未用正偏移替换物理正能量，二者的关系见 PC2。
