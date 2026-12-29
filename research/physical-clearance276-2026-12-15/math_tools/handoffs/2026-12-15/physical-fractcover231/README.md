# 第 231 轮　每根自选分数覆盖的指数误差和一张表的整条曲线

2026-12-27，诺特 NFC。[复算](check.py) · [Lean 有限引理](Audit.lean) · [PRF22–49](../physical-profile230/README.md) · [NCQ4–20](../physical-cutcurve230/README.md) · [PX11–16](../physical-prefix229/README.md)

给 \(n\) 个独立真元组，将 \(m\) 列分别洗牌。**真实槽位的后验对数概率加 \((m-1)\log n\)**，在任意正密度上，以双向指数尾逼近该根的最优分数覆盖价格。NFC8 的证明按槽生成一个概率密度，容许不同根看完样本后选不同的覆盖。没有极点数因子。代价平移至多 \(m\log m+1\)，尾尺度 \(m\)。同一批的任意根集、全部误差名次有共同的核查式 NFC12。

只取同一张后验表的各组槽位边缘，NFC17 还给 \(0\le l\le\log n\) 的整条理论价格曲线，**同一误差同时适用于所有列分组**。无需在每个前缀重算，也无需知道真条件边缘。求单个曲线值可用 \(2^m-1\) 个变量的线性规划。对由正原权迭代缩放的另一张表，NFC23 给出显式 \(O_m(\omega^2/t)\) 的 KL 误差和可行停止证书，\(\omega\) 为原权的对数振幅，\(t\) 为完整轮数。本文不给任意小表的缩放读数套用真后验的下尾。

## 1　真槽和价格

有共同资料 \(Z\) 时先给 \(Z\)，下列概率界均可按该条件使用后再平均。设 \(M=[m]\)，\(m\ge2\)。真元组 \(Y\) 相对于单列边缘积 \(\mu=\bigotimes_{j\in M}\mu_j\) 的密度为 \(h=h_M>0\)，非空列集 \(S\) 上的相应边缘密度为 \(h_S\)，单列恒一。有限格可取正有界且有正下界的原权。证明逐一格使用，不要求这些界一致。按 [NCQ1](../physical-cutcurve230/README.md) 给 \(Z\) 后取 \(n\ge1\) 个独立根，或按 [PRF1](../physical-profile230/README.md) 直接取独立普通原圆。重值槽保留编号。

固定一列为锚。\(P_v\) 是给整个乱序表后格 \(v\in[n]^m\) 的所有槽来自同一根的后验概率。每一轴的每槽和均为一。上尾容许改成任一非负猜测 \(B_v\)，只要求每个锚槽和至多一，且只读乱序表和独立随机数。书写时还原真实编号，\(i^m\) 表第 \(i\) 个锚的真格。取 \(L=\log n\)，
\[
 W_i=(m-1)L+\log B_{i^m},\qquad R_i=W_i-\log h(Y^i).
\]
有零猜测时对数记负无穷。用 \(P\) 时会写明。无根号的概率取独立均匀锚。对称算法也可固定锚号。

在同一根上略去下标，定义
\[
 \begin{split}
 {\cal F}&=\{\lambda\ge0:\ \sum_{S\ni j}\lambda_S=1\ \ (j\in M)\},\qquad
 \Lambda=\sum_S\lambda_S\in[1,m],\\
 c_S(l)&=\log h_S-(|S|-1)l,\qquad
 B_f(l)=\max_{\lambda\in{\cal F}}\sum_S\lambda_S c_S(l),\\
 \phi_f(l)&=\log h-B_f(l),\qquad U_i(l)=W_i-\phi_{f,i}(l)=R_i+B_{f,i}(l).
 \end{split}                                                     \tag{NFC1}
\]
\(B_f\) 是标量，\(B_v\) 是猜测。只取整分割即 [PX11](../physical-prefix229/README.md) 的 \(\phi\)，故 \(\phi_f\le\phi\)。单列与整组覆盖给 \(\phi_f(l)\le\min(\log h,(m-1)l)\)。单列试验取 \(W=\phi_f=0\)。

## 2　固定覆盖的精确阶乘

固定 \(\lambda\in{\cal F}\)，置 \(V_i=\exp(R_i+\sum_S\lambda_Sc_{iS}(L))\)。每个指定的锚集 \(I\)，\(a=|I|\)，都有
\[
 \boxed{\displaystyle E\prod_{i\in I}V_i
       \le \left(\frac{n^a}{a!}\right)^{\Lambda-1}.}             \tag{NFC2}
\]
空集取一。固定其余真根、余根的配对和各列供 \(I\) 使用的槽集，暂不固定 \(I\) 上的实得值。其余列相对锚的 \(a\) 槽排列 \(\sigma\) 独立均匀。每个排列下与 \(V_i\) 分母中的 \(h\) 消去后，余底都是这些槽的独立单列边缘积 \(\mu^{(a)}\)。提出 \(n^{a(\Lambda-1)}\)，余式为
\[
 \frac1{(a!)^{m-1}}\int\sum_\sigma
    \prod_{i\in I}B_{v_i(\sigma)}
    \prod_S \left(\prod_{i\in I} h_S(Y_{v_i(\sigma),S})\right)^{\lambda_S}
          \,d\mu^{(a)} .                                         \tag{NFC3}
\]
此处 \(Y_{v,S}\) 指候选格的 \(S\) 坐标。给定槽值后，各排列的 \(B\) 来自同一猜测表。放开单射限制即得 \(\sum_\sigma\prod_i B_{v_i(\sigma)}\le1\)。

对每个 \(S\)，把其中一列固定为局部锚，\(F_S\) 为 \(S\) 的所有 \((a!)^{|S|-1}\) 个相对排列的 \(a\) 个 \(h_S\) 之积的和。NFC3 的单个积至多 \(F_S\)，且 \(\int F_S=(a!)^{|S|-1}\)。以每一列的整批槽为一个独立坐标逐列用 Hölder，含该列的因子权和为一，积分时保留每个因子原幂。得到
\[
 \int\prod_S F_S^{\lambda_S}\le\prod_S(\int F_S)^{\lambda_S}
        =(a!)^{m-\Lambda}.
\]
这证明 NFC2。若先看这批真元组才挑覆盖，不能直接用该常数。

对 \(z>0\) 展开子集，由 \({n\choose a}\le n^a/a!\) 和非负数 \(\Lambda\) 次幂和至多总和的 \(\Lambda\) 次幂，
\[
 E\prod_i(1+zV_i)\le
  \sum_{a=0}^n\left(\frac{(nz^{1/\Lambda})^a}{a!}\right)^\Lambda
 \le \exp(\Lambda nz^{1/\Lambda}),\qquad
 \Pr_i(\log V_i>t)\le\frac{\Lambda}{\log 2}e^{-t/\Lambda}.         \tag{NFC4}
\]
最后取 \(z=e^{-t}\)，先对乘积的对数用 Jensen，再按每个超过门槛的锚贡献至少 \(\log2\) 计数。实数 \(\Lambda\ge1\) 可直接使用。整组一块时 \(V_i=B_{i^m}\le1\)。

## 3　事后任选覆盖，按槽给一个共同概率密度

下面在 NFC3 的 \(ma\) 个槽上进行，\(a\ge1\)。把每种非空 \(S\) 和从这些列各选的一个槽组成一条边 \(e\)，大小 \(k_e=|S|\)。同一个 \(S\) 有 \(a^{|S|}\) 条边。记 \(h_e\) 为读这些槽上的 \(h_S\)。固定 \(r>0\)，给每条边初值
\[
     w_e^0=a^{1-k_e}r^{k_e},\qquad \sum_e w_e^0=a[(1+r)^m-1].
\]
按任意固定顺序读各槽 \(v\)。把 \(h_e\) 沿其所在槽的次序拆成条件密度的积，读到 \(v\in e\) 时记该项为 \(f_{ev}\)，它对本槽的单列边缘积分为一。用读前的 \(w_e\) 定义
\[
  z_v=\frac{\sum_{e\ni v}w_e f_{ev}}{\sum_{e\ni v} w_e},\qquad
  w_e\ \longleftarrow\ w_e f_{ev}/z_v\quad(e\ni v).              \tag{NFC5}
\]
其余权不动。\(z_v\) 是给先前读数后的一个归一密度，故 \(Z_*=\prod_v z_v\) 对 \(\mu^{(a)}\) 积分为一。每步权和守恒，终值满足
\[
     w_e^*=w_e^0 h_e/\prod_{v\in e}z_v,\qquad
            \sum_e w_e^*=a[(1+r)^m-1].                           \tag{NFC6}
\]
这里每条边的条件密度只使用该边已读坐标。步骤选择无需知道哪个排列正确。

现在对这 \(ma\) 个槽取**任一**精确分数覆盖 \(\gamma_e\)，即每个槽的入射权和为一。可在读完所有数据后再选。因 \(\gamma_e\le1\)，\(\log w\le w/\mathrm e\)，有
\[
 \begin{split}
 \sum_e\gamma_e\log(a^{1-k_e}h_e)
   &=\log Z_*-ma\log r+\sum_e\gamma_e\log w_e^*\\
   &\le \log Z_*+a\kappa_m(r),\qquad
 \kappa_m(r)=-m\log r+[(1+r)^m-1]/\mathrm e .                   \tag{NFC7}
 \end{split}
\]
取 \(r=1/m\) 可把 \(\kappa_m(r)\) 放大为 \(\kappa_m=m\log m+1\)。如需更小平移，可用唯一正根 \(r(1+r)^{m-1}=\mathrm e\)，这是 NFC7 右端的最小点。NFC7 同时覆盖所有排列、每根各自的全部覆盖，甚至允许跨越所给排列的其它边。

回到 NFC3，对每个排列上各根选择 NFC1 在 \(l=\log a\) 的最大者。对所用列集 \(S\) 在该行对应的边放 \(\lambda_{iS}\)，便得到一个合法 \(\gamma\)。NFC7 的上端与排列无关，余下仍用 \(\sum_\sigma \prod B\le1\)。因此
\[
 \boxed{\displaystyle
 E\exp\left(\sum_{i\in I} U_i(\log a)\right)
    \le e^{a\kappa_m}\left(\frac{n^a}{a!}\right)^{m-1}.}         \tag{NFC8}
\]
此式中 \(W_i\) 始终从 \(n\) 表取，只有理论曲线用到 \(a\)。由 \(B_f(L)\le B_f(\log a)\)，将 \(e^{U_i(L)-\kappa_m}\) 代入 NFC4 的子集展开，得
\[
           \Pr_i\{W_i-\phi_{f,i}(L)>\kappa_m+t\}
                \le\frac m{\log2}e^{-t/m}.                      \tag{NFC9}
\]
对概率为 \(\delta\) 的任意事件 \(A\)，积分尾部给出
\[
 E_i[1_A(W_i-\phi_{f,i}(L))_+]\le
 \delta\left[\kappa_m+m\left(1+\log\frac{m}{\delta\log2}\right)\right].
                                                                    \tag{NFC10}
\]
零处按连续延拓。若把 \(L\) 换成 \(L+\log z\)，\(0<z\le1\)，额外至多 \((m-1)\delta\log(1/z)\)。这可以直接支付 [PRF38](../physical-profile230/README.md) 的坏根项，无须估计坏根上的 \(\log h\) 或分数与整数之差。

## 4　真后验的另一侧和全批名次

本节 \(B=P\)，\(b_m\) 为集分割数。给乱序表后，在锚 \(i\) 的所有候选格上求和，真实后验分母正好抵消。按候选取自哪些真根的分割 \(\alpha(v)\) 分类，得
\[
 \begin{split}
 E e^{\phi_f(L)-W}
 &= E\sum_{v:v_{\rm anchor}=i} n^{1-m} h(Y_v)e^{-B_f(Y_v,L)}\\
 &\le E\sum_{v:v_{\rm anchor}=i}
       n^{1-|\alpha(v)|}\frac{h(Y_v)}
          {\prod_{D\in\alpha(v)}h_D(Y_{v,D})}
 \le \sum_{\pi}\frac{(n-1)_{\underline{|\pi|-1}}}{n^{|\pi|-1}}\le b_m .
 \end{split}                                                     \tag{NFC11}
\]
下降阶乘超长取零。第一步可先用原乱序编号求完全行和，再在该和中还原真号。第二步用 \(\alpha(v)\) 可行。最后各项的边缘积是该候选的真实底。故下尾至多 \(b_m e^{-t}\)，对整数价格也成立。这里无须先归一化候选分数。任意猜测不满足这条后验相消。

取 \(x>0\)。以概率至少 \(1-2e^{-x}\)，以下两行对**全部**非空锚集 \(I\)，\(a=|I|\) 同时成立
\[
 \boxed{\begin{split}
 \frac1a\sum_{i\in I}(W_i-\phi_{f,i}(\log a))
    &\le\kappa_m+m\log(\mathrm e n/a)+
                        \frac{x+\log(a(a+1))}{a},\\
 \frac1a\sum_{i\in I}(\phi_{f,i}(L)-W_i)
    &\le \log b_m+\log(n/a)+x .
 \end{split}}                                                    \tag{NFC12}
\]
第一行用 NFC8、\(\binom na\le(\mathrm e n/a)^a\)、\(a!\ge(a/\mathrm e)^a\)，在每一大小上分配 \(e^{-x}/[a(a+1)]\)。第二行只需对 NFC11 的 \(n\) 项平均用一次 Markov，再限制到任一子集用 Jensen。按各侧误差降排，取最大的 \(a\) 项即同时控制每个名次及前 \(a\) 项平均。第一行改用 \(L\) 仍成立。把两行分别用于正误差集与负误差集也可控制绝对值。这里没有要求各锚误差独立。

另一个名次在单个锚内部。把 \(n^{m-1}\) 个候选按 \(P_v\) 降排，用固定槽号破同分，真格位次为 \(\rho\)。令 \(H_d=\sum_{k=1}^d1/k\)。给表后
\[
 0\le-\log P_{i^m}-\log\rho,\qquad
 E[\exp(-\log P_{i^m}-\log\rho)\mid O_n]=H_{n^{m-1}}.
\]
所以 NFC12 第二行改读 \((m-1)L-\log\rho\) 仍对，第一行用此读数时，对任意 \(I\) 只需再加 \(\log H_{n^{m-1}}+\log(n/a)+x\)，例外概率再付 \(e^{-x}\)。这是按真实后验排序的名单长度界。

## 5　一张后验表同时读回所有较小尺度

### 5.1　只给本根一组槽位

对非空 \(S\subseteq M\)，设
\[
 P_{i,S}=\sum_{v:\ v_j=i\ (j\in S)}P_v,\quad
 W_{i,S}=(|S|-1)L+\log P_{i,S},\quad
 T_{i,S}=W_i-W_{i,S}.
\]
这里 \(P_{i,S}\) 是所列槽来自同一根的概率，单列恒一，整列集时为 \(P_{i^m}\)。设 \(B_S^*(L)\) 为 NFC1 的最大值并额外要求每个正权集包含整个 \(S\) 或与 \(S\) 不交。把 \(S\) 合成一列，其余各列仍各自成列，令 \(q=m-|S|+1\)。这 \(q\) 列在同一根的分数覆盖价格为
\[
           \phi_f^S(L)=\log h-B_S^*(L)-(|S|-1)L.                  \tag{NFC13}
\]
确实新整组的密度是 \(h/h_S\)，含合并列的每个集的密度相应除以 \(h_S\)，它们权和恰为一。

NFC9 和 NFC11 对 \(T_{i,S}-\phi_f^S(L)\) 都成立，常数取 \(q\)。上尾证明时可把每根 \(S\) 的正确拼接全给，让猜测器忽略其余行的拼接。从这张合并表可将 \(S\) 各列重新独立编号，重建原表分布。用目标行给定的 \(S\) 槽位，候选格分数 \(P_v/P_{i,S}\) 之和为一，因此适用 NFC9。下尾证明只在 \(S\) 取一列作锚，**只给该锚真实的 \(S\) 槽位**。此时 \(P_v/P_{i,S}\) 恰为其余槽位的联合后验，按 NFC11 消去，再按真来源分组。给整批拼接后的真后验通常不同。换锚时取均匀真根，各轴的 \(P_v\) 都是同一联合表。\(S=M\) 两边均为零。

### 5.2　分数覆盖的确定性恒等式与交叉项

本段只讨论同一根的有限集函数。记
\[
 d=\max_{A,B}\big[c_A(L)+c_B(L)-c_{A\cup B}(L)-c_{A\cap B}(L)\big]_+ ,
 \qquad C_m={m\choose2},
\]
只取相交而互不包含的 \(A,B\)，空族取零。括号内为
\(-i(Y_{A\setminus B}:Y_{B\setminus A}\mid Y_{A\cap B},Z)\)。因此 \(E e^d\le1+4^m\)。对任意非空集函数 \(u\) 写 \(F(u)=\max_{\lambda\in{\cal F}}\sum_D\lambda_D u_D\)，\(s_D=|D|-1\)。置 \(B=B_f(L)\)，\(p_D=B_D^*(L)-B\)。对所有 \(\alpha\ge0\) 同时有
\[
 \boxed{\displaystyle
 -\tfrac12m(m-2)d\ \le\
 F(p+\alpha s)-[B_f(L-\alpha)-B]\ \le\ (C_m+m-1)d .}           \tag{NFC14}
\]

**下界。** 取 NFC1 在 \(L\) 的线性规划最优对偶 \(u_j\)，满足 \(\sum_j u_j=B,\ \sum_{j\in D}u_j\ge c_D(L)\)。有限原问题可行有界，单列给 \(u_j\ge0\)。记 \(g_D=c_D(L)-\sum_{j\in D}u_j\le0\)。原最优覆盖中正权集均有 \(g_D=0\)，
\[
 F(g+\alpha s)=B_f(L-\alpha)-B,\qquad
             g_{A\cup E}\ge g_A+g_E-d\quad(A\cap E\ne\varnothing).
\]
后式来自交叉差及 \(g_{A\cap E}\le0\)，套嵌时也成立。从 \(D\) 开始，遇到一个原最优正权集与现有集合相交而未包含在内，就并入。至多 \(m-|D|\) 步后得到 \(T\)，每个原正权集或包含于 \(T\) 或与 \(T\) 不交。将包含于 \(T\) 的各项整体换成权一的 \(T\)，精确覆盖不变，给
\[
                   p_D\ge g_T\ge g_D-(m-|D|)d.                  \tag{NFC15}
\]
单列另有 \(p_D=0\ge g_D\)。对任一覆盖，非单列总权至多 \(m/2\)，得 NFC14 下界。

**上界。** 令 \(\eta_D=\max_{T\supseteq D}g_T\)。在给 \(D\) 的约束覆盖中，包含整个 \(D\) 的权和为一，其余 \(g\le0\)，故 \(p_D\le\eta_D\)。取 \(A,B\) 的最大扩集，它们的并、交分别包含 \(A\cup B,A\cap B\)。在 \(A\cap B\ne\varnothing\) 时推出
\[
              \eta_A+\eta_B\le\eta_{A\cup B}+\eta_{A\cap B}+d.
\]
\(s\) 在这里的四项差恰为零。因此 \(\eta_D+\alpha s_D+d\binom{|D|}{2}\) 对相交集合超模。依 [NCQ11](../physical-cutcurve230/README.md) 的消交证明，其最优覆盖可取整分割。具体地，在最优者中再最大化 \(\sum_D\lambda_D|D|^2\)，两项交叉时移相同权到并和交会严格增大后者。所余套嵌集合沿各点的包含链用单位区间分配权，共取一个均匀点便给整分割。
故 \(F(\eta+\alpha s)\) 至多为整分割最大值加 \(C_m d\)。

对任一整分割 \(\pi\)，为每块取一个实现 \(\eta_D\) 的扩集。反复合并任何两个有交的扩集，重复项同样合并。按 NFC15 前的不等式，每步 \(g\) 的总损失至多 \(d\)，共至多 \(m-1\) 步。终局得到 \(\pi\) 的一个合并分割 \(\rho\)，且
\[
 \sum_{D\in\pi}(\eta_D+\alpha s_D)
     \le\sum_{T\in\rho}(g_T+\alpha s_T)+(m-1)d,
\]
因 \(\sum_{T\in\rho}s_T=m-|\rho|\ge m-|\pi|\)。这证明 NFC14。若 \(d=0\)，NFC14 是精确等式。全程只对**列集合**消交，不要求 \(n^m\) 表能分解成整数排列。

### 5.3　读数与全部名次

给一根的所有 \(P_S\)，算
\[
 \widetilde\phi(l)=W-F\big((\log P_S+(L-l)s_S)_S\big),\qquad
 \epsilon=\max_{S\ne\varnothing}|T_S-\phi_f^S(L)|.
                                                                   \tag{NFC16}
\]
这是单张表的读数。在 \(l=L\)，每个 \(P_S\le1\)，单列等于一，所以 \(\widetilde\phi(L)=W\)。由 NFC13，\(\log P_S-p_S=(W-\phi_f(L))-(T_S-\phi_f^S(L))\)。单列差恒零，非单列差至多 \(2\epsilon\)，且非单列权和至多 \(m/2\)。代入 NFC14 得
\[
 \boxed{\displaystyle
 \sup_{0\le l\le L}|\widetilde\phi(l)-\phi_f(l)|
    \le (m+1)\epsilon+(C_m+m-1)d .}                             \tag{NFC17}
\]
对整数曲线 \(\phi\) 比较时再加 \(C_m d\)，由 NCQ11 即得。读出整个分段线性函数时也可把 \(F\) 换成最大整分割分数。此时 NFC14 上界仍真，下界另付 \(C_m d\)，因 \(F(g+\alpha s)\) 与整分割之差至多 \(C_m d\)。整分割分数按块数 \(b=1,\ldots,m\) 只须保留最大截距，得斜率为 \(m-b\) 的至多 \(m\) 条直线。截距可按「在剩余列中列举含其首列的一块」的递推计算，无需列出所有分割。

### 5.4　列的任意分组一起读

对整分割 \(\rho\)，只准使用若干完整 \(\rho\) 块的并集。记限制后的最大值为 \(F^\rho\)，\(s_\rho=m-|\rho|\)。将每个块正确拼成一列时的理论价格和只从原表读出的估计分别为
\[
 \phi_f^\rho(l)=\log h-F^\rho(c(l))-s_\rho l,\qquad
 \widetilde\phi^\rho(l)=W-F^\rho((\log P_S+(L-l)s_S)_S)-s_\rho l .
                                                              \tag{NFC17a}
\]
首式沿 NFC13，将每个合并块的 \(\log h_D\) 共减一次。第二式不需要全批各块的真拼接。仅 \(S\) 一个合并块时，在 \(l=L\) 恰为 \(T_S\)，因 \(P_D\le P_S\) 对所有 \(D\supseteq S\) 成立，而其余块取单列即可。

NFC14 中把 \(F\) 的两侧都限制到 \(F^\rho\)，中间的基准 **\(B=B_f(L)\) 保持为原全表的最大值**。NFC15 仍逐个允许集成立。上界中并、非空交在允许族内封闭，故消交得到的整分割 \(\pi\) 合并了 \(\rho\)。扩集可以临时切开 \(\rho\) 的某块，但终局是 \(\pi\) 的合并分割，所以每一项重新合法。因此 NFC17 连同同一右端对所有 \(\rho\) 同时成立，不必再加分割数。

例如在给定 \(Z\) 的 \(m\) 列中取不交的 \(A,B,C\)，\(A,B\) 非空，余列记 \(O\)。空块删去，以下四个价格之差也可用同一张表，误差至多 NFC17 的四倍
\[
 \phi_f^{O|A|BC}(l)+\phi_f^{O|AC|B}(l)
       -\phi_f^{O|ABC}(l)-\phi_f^{O|A|C|B}(l).                 \tag{NFC17b}
\]
当这四组的最优覆盖在合并列上皆取单列时，四个未截断分数中的整根、\(O,A,B\) 密度相消，只余 \(\log(h_{ABC}h_C/(h_{AC}h_{BC}))\)，即实得 \(i(A:B\mid C,Z)\)。一般时它给出了随 \(l\) 的有符号价格曲线。三列且 \(O\) 空时，估计在 \(l=L\) 正好回到 PRF2 的槽位读数。这里未假设高阶分组的猜测可由各块后验概率直接相乘。

取 \(K_m=1+(2^m-1)(1+m/\log2)\)。NFC9、11、13 和 \(b_q\le q^q\) 给
\(\Pr_i\{\epsilon_i>\kappa_m+t\}\le(K_m-1)e^{-t/m}\)，\(t\ge0\)。积分即得 \(E_i e^{(\epsilon_i-\kappa_m)/(2m)}\le K_m\)。记 \(E_i^*=\max_\rho\sup_{0\le l\le L}|\widetilde\phi_i^\rho(l)-\phi_{f,i}^\rho(l)|\)。重复 NFC12 第二行的证明，除去概率至多 \(2e^{-x}\)，对任意非空 \(I\) 同时有
\[
 \frac1a\sum_{i\in I} E_i^*
 \le (m+1)[\kappa_m+2m(\log K_m+\log(n/a)+x)]
   +(C_m+m-1)[\log(1+4^m)+\log(n/a)+x].                        \tag{NFC18}
\]
所以同批所有根可以先各自挑尺度和列分组，随后按误差降排，所有名次一起检查。具体记 NFC18 右端为 \(e_a\)。给每根任取 \((\rho_i,l_i)\)，用 \(X_i,\widetilde X_i\) 表对应的理论值和估计值。误差严格大于 \(e_a\) 的至多 \(a-1\) 根，故在同一事件上同时有
\[
 \#\{i:X_i>v+e_a\}-(a-1)
   \le\#\{i:\widetilde X_i>v\}
   \le\#\{i:X_i>v-e_a\}+(a-1)
   \qquad(1\le a\le n,\ v\in\mathbb R).                         \tag{NFC18a}
\]
写 \(X_{[k]}\) 为降排第 \(k\) 值，对 \(a\le k\le n-a+1\) 就有
\(X_{[k+a-1]}-e_a\le\widetilde X_{[k]}\le X_{[k-a+1]}+e_a\)。这是同批两个经验分布间的比较。若选择依赖实得样本，不能把右端的经验频率自动当成某个事前固定量的独立抽样。

若只保留了乱序观测，可在给表后按真后验重抽**整组排列一次**取得同样的联合律。不能让各锚独立重抽。这里逼近同一根的理论曲线，未控制各个随机前缀上重算的后验。只由这一张表也没有保证 \(l>L\) 仍可恢复。

## 6　任意列数的缩放和停止

### 6.1　可见残差直接控制一个可行表

给正张量 \(K_v\)，\(\omega=\max_v\log K_v-\min_v\log K_v\)。可先约去任何已知的单槽因子，在约后表上启动迭代。令 \(Q\) 是乘单槽正因子使全部槽和为一的唯一缩放，存在性与唯一性见 NCQ4–5。由 \(K\) 先平衡锚轴得 \(B_0\)，此后依次平衡各轴，每轮末轴为锚。一次平衡即每格除以本轴所在槽当前之和。各时刻总质量均为 \(n\)。本节小写 \(b=B/n,\ q=Q/n\)，轴边缘 \(b_j\)，\(u\) 为 \(n\) 槽均匀概率，\(r_j=\mathrm{TV}(b_j,u)=\frac12\|b_j-u\|_1\)。

将各轴乘子的对数分别记 \(a_j^B,a_j^Q\)。每轴未更新时初值为零，更新时该轴自己的乘子重置成只带其它轴乘子的行和倒数，故各自振幅均至多 \(\omega\)。对 \(Q\) 同理。于是
\[
 D(q\Vert b)+D(b\Vert q)
   =\sum_j\langle u-b_j,a_j^Q-a_j^B\rangle
   \le 2\omega\sum_j r_j=:E(B).                                \tag{NFC19}
\]
下文的 \(D\) 是概率 KL。无需知道 \(Q\) 即可算右端。

还可用同一上端给出显式的 \(H\)。每轴从 \(b_j\) 搬到 \(u\)，在原位保留 \(\min(b_j(i),u(i))\)，剩余用超额乘缺额再除以总超额 \(r_j\) 分配。\(r_j=0\) 时不动。将联合搬运表的每行除以源质量得到随机核 \(A_j\)，置 \(h'=b(\bigotimes_j A_j)\)，\(H=nh'\)。全部边缘都是 \(u\)，且在此耦合下任一轴变化的总概率至多 \(\sum_j r_j\)。由 KL 的数据处理
\[
 D(h'\Vert u^{\otimes m})\le D(b\Vert\bigotimes_j b_j)
     =D(b\Vert u^{\otimes m})-\sum_j D(b_j\Vert u).
\]
故 \(h'\) 的熵至少等于 \(b\) 的熵，从而
\[
 D(q\Vert b)\le D(h'\Vert b)
 \le \langle b-h',\log b\rangle
 \le\omega\,\mathrm{TV}(b,h')+\omega\sum_j r_j\le E(B).         \tag{NFC20}
\]
第一步用 \(D(h'\Vert b)=D(h'\Vert q)+D(q\Vert b)\)，最后拆出原权及单轴乘子。每次作用一个 \(A_j\) 是对角加秩一，整张可行表在 \(O(mn^m)\) 次实算术内可得。若只需要证明残差，可以直接取 \(H=Q\)。此时 NFC19 和下述次数界都可认证，程序无需真的算出 \(Q\)。

### 6.2　完整一轮的费用

第 \(t\) 轮末的表记 \(B_t\)，\(D_t=D(q\Vert B_t/n)\)。在由 \(t\) 到 \(t+1\) 的一轮里，用 \(v_j\) 记第 \(j\) 轴在**即将更新前**的边缘 TV。该步全表归一后的 TV 变化恰为 \(v_j\)，KL 降量为 \(D(u\Vert b_j^{\rm before})\ge2v_j^2\)。在整轮开始，末轴已平衡，其余每轴初始的 TV 至多 \(v_1+\cdots+v_j\)。所以
\[
 \sum_j r_j(B_t)\le\sum_{j=1}^{m-1}(m-j)v_j,\quad
 D_t^2\le E(B_t)^2\le A_m(D_t-D_{t+1}),\quad
 A_m=2\omega^2\sum_{j=1}^{m-1}j^2 .                              \tag{NFC21}
\]
这是先估轮首残差，再对本轮更新用 Cauchy。若从轮末倒推，不能照搬首项的 \(D_t\)。

初值满足 \(D_0\le\omega^2/8\)。令 \(b_*=K/\sum K\)，\(u_*=u^{\otimes m}\)。平衡一次只减散度，且
\[
 D(q\Vert b_*)=D(u_*\Vert b_*)-D(u_*\Vert q)
 \le\log E_{u_*}K-E_{u_*}\log K\le\omega^2/8 .                   \tag{NFC22}
\]
末步对 \(\log E_{u_*}K^s\) 在 \(0\) 作展开，其二阶导为倾斜概率下 \(\log K\) 的方差，至多 \(\omega^2/4\)。当 \(\omega>0,D_{t+1}>0\)，NFC21 给 \(1/D_{t+1}-1/D_t\ge1/A_m\)。令 \(S_m=\sum_{j=1}^{m-1}j^2\)，便有
\[
 \boxed{\displaystyle
 D_t\le\frac{2S_m\omega^2}{t+16 S_m},\qquad
 \min_{t\le j<2t}E(B_j)\le\frac{2S_m\omega^2}{\sqrt{t(t+16 S_m)}}
               \quad(t\ge1).}                                  \tag{NFC23}
\]
第二式因 \(\sum_{j=t}^{2t-1}E(B_j)^2\le A_mD_t\)。零振幅或散度到零时已平衡。给 \(\zeta>0\)，要 \(D_t\le\zeta\) 可按首式预定 \(t\)，也可检查 NFC19 提前停。若还要显示 NFC20 的具体 \(H\) 且由可见残差认证，取 \(t=\max(1,\lceil A_m/\zeta\rceil)\)，最迟在第 \(2t-1\) 轮末有一次 \(E\le\zeta\)。每轮 \(O(mn^m)\) 次实算术，未计原格积分、随机根抽取及浮点舍入。

### 6.3　近似输入另计

若约去单槽因子后 \(\log\widetilde K-\log K=\Delta\)，\(\|\Delta\|_\infty\le\epsilon_0\)，令 \(\widetilde q\) 为新精确缩放除以 \(n\)。在 \(\widetilde K\) 上运行 NFC19–23，\(\omega\) 用新振幅。任意边缘均为 \(u\) 的概率 \(p\)，包括后验 \(P/n\)，满足
\[
 \begin{split}
 D(p\Vert b_t)&=D(p\Vert\widetilde q)+D(\widetilde q\Vert b_t),\\
 D(p\Vert\widetilde q)-D(p\Vert q)
   &=D(q\Vert\widetilde q)+\langle q-p,\Delta\rangle\\
   &\le\min\{2\epsilon_0,\ \epsilon_0^2/2+\epsilon_0\sqrt{2D(p\Vert q)}\}.
 \end{split}                                                     \tag{NFC24}
\]
各式由单槽消项。第二行也等于 \(-D(\widetilde q\Vert q)+\langle\widetilde q-p,\Delta\rangle\)，给首上端。以 \(q e^\Delta/\sum q e^\Delta\) 作底套 NFC22 得 \(D(q\Vert\widetilde q)\le\epsilon_0^2/2\)，再用 Pinsker。首式保证迭代误差可直接加到全表平均的后验比较，不能无额外论证把它变成对每个极稀有格的对数保证。

## 7　反查边界与实物对照

**严格的分数差。** 取三列二值，按一个格中一的数目 \(0,1,2,3\)，分别给**每格**概率 \(918,2,25,1\) 除以 \(1000\)。单列取一概率 \(53/1000\)，两列全一概率 \(26/1000\)。在 \(111,\ n=2\)，令
\[
 c=\log\frac{0.026}{2(0.053)^2},\qquad
 c_*=\log\frac{0.001}{4(0.053)^3}.
\]
这里 \(0<c_*<c\)。整分割最大值为 \(c\)，三边各半给 \(3c/2\)。因两条边共点，三条边合计权至多 \(3/2\)，提出整组权后也不会更大。分数价格比整数价格严格低 \(c/2=0.766060405\ldots\)。这个例子保留了真实正联合律，不能在 NFC1 中逐根直接去掉非整数覆盖。

**槽位资料的限度。** 独立两列令 \(h=1\)。若偷看真对应并在各真格报一，则每个锚都得 \(W=L,\ \phi_f(L)=0\)。NFC9 对固定足够大的 \(t\) 便被违反。相反，只看乱序资料却把某些槽报零，真格落在那里时下尾可以无穷大。NFC11 的分母必须是对应条件下的真后验。即使知道全部小表分数，[NCQ29–30 的两种正转移](../physical-cutcurve230/README.md) 仍可具有相同的普通正幂迹及高概率相同的固定批量配对表，而长段信息在一者趋零、另一者趋于无穷。这解释了 NFC17b 中的截断条件。

**原场接口。** 取 [PRF30–33](../physical-profile230/README.md) 的普通四维各向同性基本表示 \(SU(2)\) Wilson 圆，周期 \((t,x,y,z)=(4,4,8,32)k\)，每正边概率 Haar，逆边随正向取逆，每张正面一次 \(e^{-\beta(1-\Re U_p)}\)，\(\Re\) 为实半迹。保留真实时键、全 Gauss 迹和全部扇区及重数。若按墙、行和开口拆列，真实原键只能归一列，四角横键随行读。每个格都用全体未报告键的原权积分，可约去正的单列乘子。依赖多列的真回程须保留。普通独立原圆的读数与 [NCQ1–3](../physical-cutcurve230/README.md) 先给共同 \(Z\) 才独立的补全是两种试验，各自用对应的 \(h_S\)。

在同一裸史、指定支撑相、共同四体积扣除及 NCQ3 的有界普通 S1 合取上，仍按原先的次序固定几何、步整相容、余量和物理门槛，再取晚外盒、各盒自己的充分细格，原二重限后增层，物理长管后置。NFC10 支付任意列数下坏集的后验上尾，NFC20–24 给有限实算术的缩放误差。若只给出这些估计，尚缺在真原作用上压低固定门槛信息逃逸的上端。NFC18 允许事后选读数，未把固定门槛的物理前提提升成随格移动的门槛，亦未证明原四维质量隙。

三类反向对照沿用 [NCQ §8](../physical-cutcurve230/README.md) 和 [PRF §7.3](../physical-profile230/README.md)。

* 紧致 \(U(1)\) 保留绕数、平坦角及整数通量。非紧三色 Maxwell 先作规变和零模商。自由横模 \(E=2a_{\rm lat}^{-1}\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\) 给 \(xE\to2\pi\)，但固定 \(Y\) 后增 \(x\) 时 \(YE\to0\)。前述正表估计不能排除这种限序差。
* 四维共形定形盒可以有有界普通热迹。Banks–Zaks 和热边界 \(\mathcal N=4\) 仍要核对物质场、时间边界、正性和开窗前提。程序用 \(E_r=r/u\) 在热长 \(u\) 的几何级数检查「有界迹与首能趋零可共存」的算术，只是尺度例子。
* 固定物理厚度 \(Z_c\) 的三维 Ising 解禁闭点有 \(Z_c/u_j\to0\)。该几何不满足随层增长且有固定正余量的要求。

## 8　来源与复算

前件为 [NFG7–10](../physical-flag229/README.md) 的子集展开、[PX11–16](../physical-prefix229/README.md) 的来源分割、[NCQ4–11](../physical-cutcurve230/README.md) 的分数覆盖与单槽消项、[PRF34–49](../physical-profile230/README.md) 的三列缩放及读数。新推导在上述正密度和有限线性约束内完成。没有另引外部研究结论。

在项目根运行

```bash
python3 -IB math_tools/handoffs/2026-12-15/physical-fractcover231/check.py --lean
```

同目录单跑 `python3 -IB check.py` 只需 Python 标准库。启用 `--lean` 时查找已有 VerifiedCore 的 Lean 与 Mathlib 4.32.0，可通过 `VERIFIED_CORE` 指定该目录。程序不下载、不写数据、不改库。输入在 [check.py](check.py) 内生成。极点枚举只作小维度独立复核，证明 NFC7–10 没有枚举。

| 范围 | 复算记录 |
| --- | --- |
| NFC2–4、11、13 | 912 批二至四列正表，对 55,904 个指定覆盖子集项求期望，另核 20,000 个换锚或合并列的后验读数。二至四列精确覆盖多面体有 2、6、42 个极点。 |
| NFC5–8 | 844 个逐槽条件节点，848 个完整叶。归一、终值及守恒用有理数逐项验。对 20,768 个排列逐根最大化，核对共同密度上端。另以含 \(\sqrt2/2\) 的凸组合复算列 Hölder。 |
| NFC14–18 | 对每根及每个列分组，检查全部候选直线交点及区间端点，共 70,269 次。另在 240 个独立集合函数上检查 6,546 次，其中 185 个函数的交叉亏损为零。 |
| NFC18a | 用含并列值的整数读数核对 3,675 个名次带和 22,491 次开阈值频率。 |
| NFC19–24 | 二至六列共 28 个初始有理修复表，672 个整轮、2,592 次单轴更新。对 581 次非平凡修复及其余各次检查边缘、KL 和停止上端。 |
| [Audit.lean](Audit.lean) | 40 条有限引理，含 `coordinate_holder`、`all_moments`、`mass_step`、`all_covers`、`adaptive_integral`、`shadow_margin`、`uniform_curve`、`prefix_count`、`all_rounds` 和 `window`。警告即错，逐名核对依赖仅允许 `propext`、`Classical.choice`、`Quot.sound`。 |

小表的联合法、槽概率和线性方程用有理数。对数、非整数幂、曲线交点与多轮缩放用双精度核查，公差见程序。计数给出该次运行结果。Lean 只证文件列出的有限求和、更新与代数推论，未形式化条件测度、整套线性规划对偶、消交构造或物理极限。没有生成 Wilson 生产样本。
