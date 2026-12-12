# 对完整 Wilson 圆作极小的磁系数扰动后混合，高阶测试能认出分支

**反向定理。** 这个例子保留四维周期几何、全部基本面、两条完整时间弧、精确电核和规范对称。每个分支都是正的 Wilson 面权，只有一张内片的某些空间面系数从 \(\beta\) 改到 \(\beta\pm e^{-\beta}\)。用等概率混合两个分支，得到一份新律。在这份新律上，存在逐边至多一次、上确界至多 1 的不变多项式 \(p(w)\)，使
\[
      \operatorname{Var}p\ge c,\qquad
      \mathcal D_j(p)\le C\beta^3 e^{2\beta}/L^3=o(a).                \tag{1}
\]
这里 \(c>0\) 固定，\(L\) 偶，\(La=P\) 固定，\(\beta/\log(1/a)\to11/(3\pi^2)\)，\(\mathcal D_j\) 为[切口归一](../two-cut-gap/CUT.md)的混合导数型。允许同边重复的全导数版本也成立。潜在分支号 \(\sigma\) 与 \(p\) 的交叉有固定正下端。

因此仅用“逐面指数小的参数误差”作跨尺度换律，需要另外验证大面积上一致的效应。此定理**没有**给出任一单支 Wilson 律的反例。混合后的有效空间先验含全局共同变量。该变量也不代表原构造的局部时间差源。与[独立环的反例](MIXTURE.md)相比，这里的比较始终在有全部面相互作用的真实有限圆上进行。

## 1　分支与两种面能

固定 \(L/8\le j\le3L/8\)，只读 \(+j\) 一道缝。按[主稿](FULL.md)的 \(X,Y,w\) 记号，把 \(X\) 所在片的每张空间 \(12\) 平面按棋盘取黑格，共 \(n=L^3/2\) 张互不共边的基本方环。设
\[
     Y_i=\beta(1-P_i(X)),\qquad
     Z_i=\beta\left(1-\operatorname{Re}\prod_{e\ {\rm 绕行}\ i} (w_e/2)\right).
\]
上式乘积的每个因子都是 \(w_e/2\)，反向边作四元数共轭。\(Y_i\) 是一个标量面能，和外邻链接 \(Y_e\) 以下标区分。两量非负且均至多 \(2\beta\)。以 \(\mu\) 记原各向同性律，取 \(\delta=e^{-\beta}\)。对 \(u\in[-1,1]^n\) 定义
\[
    d\nu_u=\frac{\exp[-(\delta/\beta)\sum_i u_iY_i]}
                  {E_\mu\exp[-(\delta/\beta)\sum_i u_iY_i]}d\mu .
                                                                    \tag{2}
\]
给定确定符号列 \(s_i=\pm1\)，抽 \(\sigma=\pm1\) 等概率，再抽 \(\nu_{\sigma s}\)。两支只在内侧的 \(X\) 磁先验上变化。把归一常数收入内侧即有 \(\alpha(dX)\zeta(dY)e^{\beta X\cdot Y}\) 形式，\(\zeta\) 不变。全部改变都避开跨步电面。

以下两个估计对所有 \(u\) 一致。只需要空间平均。
\[
 \begin{split}
 &n^{-1}\sum_i E_{\nu_u}(1+Y_i+Z_i)^4\le C,                       \tag{3}\\
 &\liminf_{\beta\to\infty}\;\inf_u\ n^{-1}\sum_i
               \operatorname{Cov}_{\nu_u}(Y_i,Z_i)\ge 3/128 .      \tag{4}
 \end{split}
\]

## 2　同向面集的指数矩与平均尾界

原律中每张面能记为 \(W_p=\beta(1-\operatorname{Re}U_p)\)。对任意一组同一取向的不同面 \(\mathcal A\)，有
\[
              E_\mu\exp[\tfrac12\sum_{p\in\mathcal A} W_p]
                  \le C_0^{|\mathcal A|}.                         \tag{5}
\]
为证此式，选该取向中的一个轴当时间轴，将这些电面的系数降至 \(\beta/2\)。用未除行归一的核 \(k_v(x,y)=e^{-v(1-x\cdot y)}\)，行质量 \(z(v)\)，第 \(m\) 级乘子 \(z(v)c_m(v)\)，\(c_m(v)=I_{m+1}(v)/I_1(v)\)。由[单面反射的乘子证明](../proof52/README.md) \(c_m\) 随 \(v\) 递增，\(z(\beta/2)/z(\beta)\le C_0\) 对 \(\beta\ge2\) 一致。这给 \(0\le k_{\beta/2}\le C_0 k_\beta\) 的二次型比较。张量乘积、物理规范投影和两端磁半权共同夹乘后，每个时间步的正转移满足 \(0\le A_\ell\le C_0^{n_\ell}A\)，\(n_\ell\) 是该步降系数的边数。无须 \(A_\ell\) 两两对易。按 Schatten Hölder 与有序谱单调性
\[
      \left|\operatorname{Tr}\prod_{\ell=1}^L A_\ell\right|
       \le\prod_\ell(\operatorname{Tr} A_\ell^L)^{1/L}
       \le C_0^{|\mathcal A|}\operatorname{Tr} A^L.
\]
各步都保当地时间键积分，因各边核对左右平移等变。上式分子正是未归一的改面配分，给 (5)。

由 (2)，相对熵 \(H(\nu_u\mid\mu)\le4\delta n\)。对 \(m\) 张固定同向面，令 \(N_z=\sum 1_{\{W_p>z\}}\)。展开 \(\prod_p[1+(e-1)1_{\{W_p>z\}}]\) 并对每个子集用 (5)，有
\[
    E_{\nu_u}N_z\le H(\nu_u\mid\mu)+\log E_\mu e^{N_z}
             \le4\delta n+C m e^{-z/2}.                           \tag{6}
\]
第一步是相对熵变分上界，可用 Jensen 直接证明。\(W_p\le2\beta\)，对 \(z\in[0,2\beta]\) 积分给任意固定阶的空间平均矩上界，误差 \(C_k\delta \beta^k=o(1)\)。若取若干取向分别估计，固定重数的重复只改变常数。

\(Z_i\) 恰是每条边任选 \(X_e,Y_e\) 后 16 个环能的平均。把选择 \(Y_e\) 的各边逐个换回 \(X_e\)，群乘积之差的弦长至多相应 \(|Y_e-X_e|\) 的和。平方弦长正是两倍缺额，故
\(Z_i\le5(Y_i+\sum_{e\in i} W_{p_e})\)，\(p_e\) 为跨缝电面。对这些面使用 (6) 得 (3)。

## 3　非均匀扰动下的一层能量饱和

写 \(S_\ell\) 为时间步 \(\ell\to\ell+1\) 上全部电面能，加两端各一半空间磁面能。仅在这一步将转移 \(A_\beta\) 换为 \(A_{(1-v)\beta}\)，包含两端磁半权。对 \(0<v<1/4\) 仍用未归一配分和正转移。Schatten Hölder 给
\[
 E_\mu e^{v S_\ell}
     \le\left(\frac{Z_L((1-v)\beta)}{Z_L(\beta)}\right)^{1/L}.
\]
用[原格周期能量](../../../../scalar/equilibrium_energy.md)对右边沿参数积分，得
\[
 \frac{E_{\nu_u} S_\ell}{L^3}
 \le \frac{4\delta n}{vL^3}
     +\big(9/2+o(1)\big)\frac{-\log(1-v)}{v}.
\]
先固定 \(v\) 送 \(\beta\to\infty\)，再送 \(v\downarrow0\)。上极限至多 \(9/2\)，对 \(u,\ell\) 一致。这里仅用未扰动压力的近邻参数值。

以下核对如何用这个空间平均界。对每个 \(i\) 取半宽 \(R=\lfloor\beta^{1/200}\rfloor\) 的四维盒，中心在目标面的基点。好壳选取和树高斯比较沿用[主稿第 2 节](FULL.md)。坏壳概率的**空间平均**为 \(O(\beta^{-1/50})\)。确实，前一个上端对每个时间步成立，非负性给时间层上全部取向能量和的 \(O(L^3)\) 上端。对所有 \(i\) 的 \(B_{R+2}\) 求和，每个涉及的时间步中各面至多出现 \(C R^3\) 次，步数 \(O(R)\)。除以 \(n\) 后盒能平均 \(O(R^4)\)，再用 Markov 即得。好壳下，相对未改作用的整盒条件密度比介于 \(\exp(\pm C\delta(R+1)^3)\)，只因同一磁片上接触盒的改动数为 \(O(R^3)\)。所以主稿第 2 节的比较，包括能量均值和任一固定阶矩，均只多出任意逆幂以下的误差。

为避免把空间平均误当作点态界，对组成 \(S_j\) 的每一张面，使用其自身基点处的盒。上段坏壳平均的计数同样适用。每面好壳下的条件平均为
\(3(P_R)_{pp}/2+|m(p)|^2/2+o(1)\)，且 \((P_R)_{pp}=1/2+o(1)\)。坏壳能量非负，所以 \(S_j/L^3\) 的平均至少 \(9/2-o(1)\)，而所有正权重的非负均值平方合计为 \(o(L^3)\)。现在只保留选中的黑面及其相邻电面，这些面的重数有共同上端、在 \(S_j\) 中的权重至少 \(1/2\)。对它们改用各自对应的黑面中心盒也成立。具体做法是在 \(S_j\) 的求和中按出现次数均分该面权，每份采用对应的中心盒，其余面保持原选择。距中心至多两格，坏壳计数及投影亏损不变。因此
\[
 n^{-1}\sum_i E_{\nu_u}\left[1_{G_i}
         (|m_i(p_i)|^2+\sum_{e\in i}|m_i(p_e)|^2)\right]\to0.       \tag{7}
\]

在中心盒条件高斯下，记 \(F_i\) 为 \(X\) 面的线性曲率，\(D_e\) 为相邻电面的线性曲率，吸收相应有向符号。真实 \(Y_i,Z_i\) 在共同球上分别由
\[
      \tfrac12|F_i|^2,\qquad
      2^{-4}\sum_{J\subseteq i}\tfrac12|F_i+\sum_{e\in J}D_e|^2   \tag{8}
\]
逼近。因为在选边环里替换一条边的线性增量正是同边电面的有向旋度，包括两条时间键。逐环误差 \(O(H^3/\sqrt\beta)=o(1)\)。先对 (8) 使用有界 Lipschitz 截断，(7) 和条件高斯比较使空间平均的单矩及乘积矩误差趋零，其中中心高斯去掉全部均值。各盒的中心高斯协方差为同一平移后的 \(P_R\)，不依赖外壳。最后以 (3)、高斯矩及 Cauchy 去截断。也可逐个边缘先截断，因空间平均四阶矩有界，截断一级矩误差的均方趋零，两个一级矩之积的平均误差也趋零。

中心联合高斯中任意两项半平方范数的协方差为交叉协方差矩阵的 Hilbert–Schmidt 范数平方的一半。故 (8) 的协方差至少等于 \(J=\varnothing\) 的贡献，即
\[
       \tfrac1{16}\,\tfrac32(P_R)_{p_i p_i}^2\ \longrightarrow\ 3/128 .
\]
这证明 (4)，无需对其余 15 项的极限逐一求值。

## 4　从随机符号选出确定磁系数

先独立等概率取 \(s_i=\pm1\)，定义
\[
 T_s=-\frac{\beta}{n\delta}\sum_i s_i Z_i,\qquad
 \mathbb E_*=\text{对 }s,\sigma,\nu_{\sigma s}\text{ 依次积分}.
\]
以下有 \(\mathbb E_*[\sigma T_s]\ge c_0>0\)，\(\mathbb E_*T_s^2\le C_1\)。在 (2) 中
\[
       \partial_{u_i}E_{\nu_u} f=-(\delta/\beta)
                                 \operatorname{Cov}_{\nu_u}(f,Y_i).
\]
对 \(s_i\) 作中心差，所得一阶导数在 \([-1,1]\) 作平均。用 \(\sigma s\) 代回这一坐标的误差一致为 \(O(\delta\beta^2)\)，因为只改一面使相对密度比介于 \(e^{\pm4\delta}\)，所有面能有上端 \(2\beta\)。所以
\[
  \mathbb E_*[\sigma T_s]
    =E_{\sigma,s}\, n^{-1}\sum_i
         \operatorname{Cov}_{\nu_{\sigma s}}(Z_i,Y_i)+O(\delta\beta^2).
\]
用 (4) 可取 \(c_0=3/256\) 于所有充分大的 \(\beta\)。

平方的对角部分由 (3) 给 \(C\beta^2/(n\delta^2)=o(1)\)。非对角 \(i\ne k\) 对两个符号分别作中心差。混合二阶导数为
\((\delta/\beta)^2\kappa_{\nu_u}(Z_i Z_k,Y_i,Y_k)\)，其中 \(\kappa\) 为三阶联合累积量，即三个中心化变量的乘积均值。两个改变的参数都代回 \(\sigma s\)，在去掉前因子后误差 \(O(\delta\beta^4)\)。对固定 \(u\)，设 \(M_i=E_{\nu_u}(1+Y_i+Z_i)^4\)，则 Hölder 给
\[
 |\kappa_{\nu_u}(Z_i Z_k,Y_i,Y_k)|\le C\sqrt{M_iM_k}.
\]
故除以 \(n^2\) 后按 (3) 有共同上端。这证明二阶矩估计。代回原 \(u\) 的步骤确保 (3)–(4) 只在同一张场的空间平均上使用。

## 5　多项式信号与混合导数

取小的固定 \(t>0\)，使 \(t C_1/2\le c_0/2\)。由 \(|\sin x-x|\le x^2/2\) 得
\(\mathbb E_*[\sigma\sin(tT_s)]\ge t c_0/2\)。
令 \(\lambda=t\beta^2/(n\delta)\)，\(z_i=Z_i/\beta\in[0,2]\)，取
\[
       p_s(w)=e^{-2n\lambda^2}\operatorname{Im}
                          \prod_{i=1}^n(1-\mathrm i\lambda s_i z_i).
\]
这是规范不变的逐边一次实多项式，因选中方环互不共边。每个因子模至多 \(e^{2\lambda^2}\)，故 \(M(p_s)\le1\)。用
\(|1-\mathrm i y-e^{-\mathrm i y}|\le y^2/2\) 逐项替换，均匀误差
\(\|p_s-\sin(tT_s)\|_\infty=O(n\lambda^2)=o(1)\)。因此存在一张确定 \(s\) 使该混合律上 \(E[\sigma p_s]\ge tc_0/4\)。因为 \(E\sigma=0\)，有 \(\operatorname{Var}p_s\ge (tc_0/4)^2\)。

逐方环把因子 \(e^{-2\lambda^2}\) 分入乘积，未求导的因子模至多 1。对一环的任一非空边子集 \(A\)，有 \(\|\nabla_A z_i\|^2\le1\)，因每个张量分量至多 \(2^{-|A|}\)，共有 \(4^{|A|}\) 个。按被求导的环集合求和，点态就有
\[
 \mathcal D_j(p_s)
 \le [1+\lambda^2((1+1/\beta)^4-1)]^n-1
 \le C n\lambda^2/\beta = C_t\beta^3/(n\delta^2).
\]
整个证明从未要求不同环的 Wilson 场独立。最后
\(\beta^3/(n\delta^2 a)=a^{\,2-22/(3\pi^2)+o(1)}\to0\)。这给 (1)。

**精确边界。** 两个单支的全作用均为普通局域 Wilson 面权。本证明利用共同分支产生方差下界。混合内侧先验有一个共同符号，无法按原作用逐面因子化。允许微小误差逐面改作用，却忽略共同变量时，混合导数即使全部保留也会漏掉该方向。该定理不否定未混合原轨迹上的质量间隙。

### 还可减小改面量

只要 \(\delta\beta^k\to0\) 对每个固定 \(k\) 成立，第 2、3 节不变。取 \(\delta=a\beta^2\) 时，第 4 节的对角误差仍趋零，\(n\lambda^2=O(a)\)。因此逐边一次结论保留，费用 \(O(a/\beta)\)。

更进一步，取 \(\delta=a\beta\log\beta\)，记 \(U_i=\prod_{e\ {\rm 绕行}\ i}(w_e/2)\)，改用
\[
   \widehat z_i=|\operatorname{Im}U_i|^2,\qquad
   \widehat Z_i=\beta\widehat z_i.
\]
因 \(|U_i|\le1\)，有 \(0\le\widehat z_i\le1\)、\(\widehat Z_i\le2 Z_i\)，故 (3) 仍成立。第 3 节中用 \(F_i'\) 记相邻外片同向面曲率。把 16 个环的虚部先平均再平方，(8) 的第二项改为 \(|(F_i+F_i')/2|^2\)，误差仍为 \(O(H^3/\sqrt\beta)\)。这里 \(F_i'=F_i+\sum_{e\in i}D_e\)，故 (7) 已控制所需条件均值。

对单个颜色，记两面坐标向量为 \(b,b'\)。盒内取 \(X\) 面的一条边，其单位 1-形式的旋度 \(h\) 属于投影 \(P_R\) 的像，\(\|h\|^2=6\)，\(|\langle b+b',h\rangle|=1\)。树规范不改变旋度的像，因为对内点加梯度可以把树边调为零。因此
\[
 \|P_R(b+b')\|^2\ge1/6,\qquad
 \Big\langle b,P_R\frac{b+b'}2\Big\rangle
  =\frac{\|P_R(b+b')\|^2+\langle b,P_R b\rangle-\langle b',P_R b'\rangle}{4}
  \ge1/24-o(1).
\]
最后一步用两个对角项均趋于 \(1/2\)。高斯平方协方差公式给 (4) 的新下端 \(3(1/24)^2=1/192\)。第 4、5 节相同推理给新的确定符号列和固定正方差，此时 \(n\lambda^2=O(a\beta^2/\log^2\beta)=o(1)\)。

所得多项式逐边至多二次。对单个环全部 16 个实变量的多重指标，令
\[
    B_i=\sum_{\nu\ne0}
      \frac{\beta^{-|\nu|}}{\nu!}|\partial^\nu\widehat z_i|^2
      \le C\left(\frac{\widehat z_i}{\beta}+\frac1{\beta^2}\right).
\]
一阶估计来自平方求导，其余至总次数 8 的导数在紧球上一致有界。由互不共边和未求导因子模至多 1，含同边重复的全导数型满足
\[
 \mathcal D_j(p_s)
 \le E\left[\prod_i(1+\lambda^2 B_i)-1\right]
 \le e^{Cn\lambda^2/\beta}\lambda^2\sum_i E B_i
 \le C n\lambda^2/\beta^2=O(a/\log^2\beta).
\]
末步用了 (3)。同样可将这里的 \(\log\beta\) 换成任何趋于无穷且至多为 \(\log\beta\) 的函数。本节的两个改面量均适用下一节的时间差构造。

## 6　额外插入一个局部正因子后，换成真正的时间差

这一节**额外**在每一支乘一个局部的有界正因子，双缝律与 (1) 保持原样。可使高阶读数与一个有界、规范不变的真实时间差源 \(V\) 有共同的正交叉下端。这个源不是原存在性证明已经识别的连续态。

沿 \(a^{-1}\) 整数、\(P\) 固定且充分大的格族，在内弧深处取两个相隔一个物理时间单位的空间 \(12\) 面。可取第一时刻接近 \(-1/2\)，空间位置在原点的任一固定正体积小立方内。记
\[
       F=T_{\lfloor\sqrt\beta\rfloor}(P_{\rm src}),\qquad
       V=F-\tau_1F ,
\]
其中 \(T_k(\cos\theta)=\cos(k\theta)\)。固定前面选定的 \(s\)。还可以选择该空间位置，使未加本节因子时混合均值 \(c=E V=o(1)\)。理由是第 3 节对任一时间步成立，对这两个时刻分别给空间平均
\[
        L^{-3}\sum_x |E_{\nu_{\sigma s}}F_x-b_R|\longrightarrow0,
\]
其中 \(b_R\) 是中心高斯对应面上 \(E\cos |F_i|\)，与时间步无关。确实 \(\lfloor\sqrt\beta\rfloor\arccos(1-y/\beta)\to\sqrt{2y}\) 在 \(y\) 的固定有界区间上一致，(6) 控制空间平均尾，(7) 和中心高斯比较适用于该处的所有空间面。两支、两个时刻取平均即可。物理小立方在固定 \(P\) 时占空间的固定正比例，所以其中可选这样的点。若只需协方差，则不必进行这项选点。

只释放第一张面的一条空间边，余下全部场记为 \(\mathcal A\)。其条件律在两支和所有 \(s\) 下相同，都是 \(e^{H\cdot x}dx\) 的归一化，\(|H|\le6\beta\)。写
\[
     m=E[F\mid\mathcal A],\qquad v=\operatorname{Var}(F\mid\mathcal A).
\]
二者只读该面其余边和该边的六条 staple。[第 52 轮第 4.1 节的球帽估计](../proof52/README.md)对每个这样的 \(H\) 都给 \(v\ge10^{-13}\)。对 \(\eta=\pm10^{-14}\)，给各分支乘
\[
             1+(\eta\sigma-c)\frac{F-m}{v}.                       \tag{9}
\]
充分细时 \(|c|<10^{-14}\)，因而因子位于 \([0.6,1.4]\)。它规范不变且只读原面附近。给定 \(\mathcal A,\sigma\) 时其均值严格为 1，所以 \((\mathcal A,\sigma)\) 的律不变，包含双缝原场。另一方面 \(E[V(F-m)\mid\mathcal A,\sigma]=v\)，故新均值 \(E'V=0\)，且
\[
    E'[V p_s]= E[(V-c)p_s]+\eta E[\sigma p_s].
\]
取两种符号中绝对值较大者，得 \(|E'[V p_s]|\ge10^{-14}t c_0/4\)，而 \(\mathcal D_j(p_s)=o(a)\)。若本来只关心协方差，(9) 可去掉 \(c\)，交叉结论不变。它排除了单凭“有界局部时间差、双缝核的准确性、逐边低次数、非零局部条件方差”恢复原源逆型的推法。原作用仍须利用没有共同分支变量这一事实。

