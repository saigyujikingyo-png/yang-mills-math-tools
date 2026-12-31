# 同盒 P2 的正核列、有限矩阵和三重积分

2026-12-31。独核 [P2window438](Window.md) 后给出两个加强。其一，在同盒的第二个切口，**精确三维全零动量**上的一个有界函数按原热概率积分就能双向比较原来的 \(D\)。在实际格上，可以只取约 \(3X/2\) 条原核列，或取最接近 \(X\) 的整数条对数次复合核列。两者都给有限矩阵的充分检验，反向有同阶的选列保证。其二，放宽大费用时的比较幂次，可直接计算一个全正的三重积分，控制 \(E=XJ\) 的总幂为 \(32/3\)。

沿 [#277 §1](../physical-peakrelay277/README.md) 的同一四维各向同性基本表示 \(SU(2)\) Wilson 史、原作用、真实时间键、完整 Gauss 迹、全部中心扇区、真整数重数、换轴和平移、共同实际四体积减法。先定有限物理前缀、缝、分母、格步相容性及精度，原盒内整步加细，沿同一提取扩外盒，最后升物理层。以下不预设 S1、A277.1–2 或峰。没有取得 Wilson 全尾的独立上端。

## 1　单层审计

用 \(u_n=2^nu_0\) 作单位，省略层号。记 \(Z(t)=Z(t,4,8,32)\)，
\[
 X=Z(1)^2/Z(2),\qquad
 E=X\left[\tfrac12\log (Z(1)Z(32))-\log Z(33/2)\right].
\]
在同一普通四圆 \((2,4,8,32)\) 上，分别沿 2 和 4 取时间，对径片联合密度逐点开方成 \(A_2,A_4\)。实际格上用片 Haar。半圈转移非负、自伴正半定，两段相乘再除全迹，所以这两个核分别为本向半圈转移除以整圈迹的平方根。其谱是 \(\sqrt{p_i},\sqrt{q_j}\)，两组概率都以**本向完整热迹**为分母。\((\operatorname{Tr}A_2)^2=X\)。下文决不把 \(p_i\) 与 \(q_i\) 逐号匹配。

设 \(c=\log[Z(2)/Z(1)]\)，
\[
 F(t)=e^{-ct}Z(t)=\sum_i y_i^t,\quad
 G(l)=e^{-cl/2}Z(2,l,8,32)=\sum_j v_j^l,\quad
 F(1)=F(2)=G(4)=X.
\]
若两向首指数分别为 \(a_2,a_4\)，各自首能归零的能量为 \(w_i,w'_j\)，则
\[
 y_i=e^{a_2-c-w_i},\qquad v_j=e^{a_4-c/2-w'_j},
 \qquad y_i^2=Xp_i,\quad v_j^4=Xq_j.
\]
其中 \(a_2-c=\log[K(1)/K(2)]\)，\(K(t)=e^{-ta_2}Z(t)\)。首根仍在，\(y_1\) 可大于 1。跨空间的首指数不能逐向抹掉。校准因子在每个同体积比较中一致。

按 [#106 (6)–(7)](../../2026-12-14/physical-hotrisk106/README.md) 的 \(q=4\) 有限格等式，矩形 \((l,4l)\) 的四分之一移迹等于斜空间普通迹，方形 \((2l,2l)\) 普通迹等于该斜空间半移迹。两次去缝均向上比较。旁观边为 \(8,32\)，对齐所需步数后取 \(l=1,2\)，分别得到
\[
 G(2)\le F(1),\qquad F(4)\le G(8).
 \tag{1}
\]
记 \(D=X-G(3)\)，\(R=\sum v_j^2(v_j-1)^2\)，则 \(2D=X-G(2)+R\ge R\)。

**反向。** 写 \(\delta=X-F(3/2)\)。对数凸性给 \(0\le\delta\le E\)，且
\(\sum y_i(\sqrt{y_i}-1)^2=2\delta\)。
[#103 T9](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 在首能归零的 \(K\) 上用 \(t=1,\ c_{\rm T9}=e^{(a_2-c)/2}\)，再乘 \(e^{a_2-c}\)，故空间边 4 的奇动量满足 \(M=\sum_{\rm odd} y_i\le 2C_T\delta\)。用 [#86 (1)](../../2026-12-13/physical-shear86/SEAM.md) 把 \((3/2,4)\) 的半移迹换成 \((2,3)\) 的半移迹，再以普通 \(G(3)\) 上控。于是
\[
 D\le\delta+2\sum_{\rm odd}y_i^{3/2}
 \le\delta+2M+2\sqrt{2M\delta}\le(1+2\sqrt{C_T})^2 E.
 \tag{2}
\]
T9 使用原格非负核、真平移及整数标记极限，单有非负特征值不够。下面给出正向的另一条计幂路径。

## 2　同盒三重积分与逐列试验

令 \(H\ge X\) 为可用上端，
\[
 B=\sqrt H\,A_4,\quad s_j=\sqrt{Hq_j},\quad
 D_H=H-\operatorname{Tr} B^{3/2},\quad
 a=H-\operatorname{Tr}B,\quad R_H=\sum_j s_j(\sqrt{s_j}-1)^2 .
\]
此处 \(B\) 表示核。由 (1) 有 \(\operatorname{Tr}B\le\sqrt{HX}\le H=\operatorname{Tr}B^2\)。因 \(\operatorname{Tr}A_4^{3/2}\le X^{1/4}\)，对 \(H\) 微分即得
\[
 D_X=D,\qquad 2D_H=a+R_H,\qquad
 D+(H-X)/4\le D_H\le D+H-X .
 \tag{3}
\]
只看谱求和时定义
\[
 \mathcal R=H-2\sum_j\frac{s_j^2}{1+s_j},\qquad
 \mathcal R_0=H-2\sum_{\mathbf k_j=0}\frac{s_j^2}{1+s_j}.
\]
等价地每个被减项为 \(2Hq_j/(1+\sqrt{Hq_j})\)，是 \(Hq_j\) 乘以取值在 \((0,2]\) 的因子。直接配方给
\[
 2\mathcal R=a+\sum_j\frac{s_j(s_j-1)^2}{1+s_j},\qquad
 D_H\le\mathcal R\le2D_H,\qquad
 \mathcal R\le\mathcal R_0\le(2+4C_T)D_H .
 \tag{4}
\]
第二项与 \(R_H\) 的逐项比是 \((\sqrt s+1)^2/(1+s)\in[1,2]\)。最后一步只在反向用 T9。写 \(s_j=d\,e^{-2w'_j}\)，用 \(t=2,c_{\rm T9}=\sqrt d\) 再乘 \(d\)，得
\[
 \tau_0=\sum_{\mathbf k_j\ne0}s_j\le C_T R_H,\qquad
 \mathcal R_0-\mathcal R\le 2\tau_0 .
 \tag{5}
\]
所以充分方向允许漏任意根，只对列出的根给下界也够。反向只读全零根时，仍保留 \(q_j\) 原来的完整分母和第一向的 \(X\)。

**三重积分。** 以 \(\pi\) 记 4 切口的两片密度。以下各幂均为算子复合。置
\[
 W_H=H^{3/2}\iiint
 \sqrt{\pi(x,y)\pi(y,z)\pi(z,x)}\,dx\,dy\,dz-H
      =\operatorname{Tr}B^3-H .
\]
这是从同一份两片密度计算的积分，无需三片联合律。令
\(A(x)=\|B(\cdot,x)\|_2^2,\ C(x)=\langle B(\cdot,x), B B(\cdot,x)\rangle\)。
有
\[
 \boxed{\quad D_H\le\mathcal R\le
 U_H:=H-2\int\frac{A(x)^2}{A(x)+C(x)}\,dx
 \le W_H/2\le C_*D_H(1+\sqrt{D_H}).\quad}
 \tag{6}
\]
零分母取零。事实上对任意 Hilbert–Schmidt 算子 \(L\)，
\[
 \mathcal J(L)=H-4\Re\operatorname{Tr}(L^*B)
     +2\operatorname{Tr} L^*(I+B)L
 =\mathcal R+2\|(I+B)^{1/2}(L-(I+B)^{-1}B)\|_{\rm HS}^2 .
 \tag{7}
\]
取 \(L(\cdot,x)=g(x)B(\cdot,x)\)，逐列最优 \(g=A/(A+C)\in[0,1]\)，给 \(U_H\)。常值 \(g=1/2\) 给 \(W_H/2\)。同法可逐列只报部分非负收益，或换任意正交基逐列试算。因
\[
 W_H=a+\sum_j s_j(s_j-1)^2,\qquad
 s_{\max}\le 4+\sqrt{8D_H},
\]
最后一个上界由 \((\sqrt{s_j}+1)^2\le2(1+s_{\max})\) 得到。首值界用 \(s\ge4\) 时一份真重数对 \(R_H\) 的贡献至少 \(s^2/4\)。

**总幂。** 以下先取 \(H=X\)，写 \(W=W_X\)，有 \(s_j=v_j^2\)。因 \(s\ge2\) 时 \(s(s-1)^2\ge s^3/4\)，
\[
 0\le L_4:=F(4)-X\le G(8)-X
 =2W+\sum s_j^2(s_j-1)^2\le(2+(8+4W)^{1/3})W .
 \tag{8}
\]
又 \(L_4=\sum y_i(y_i-1)^2(y_i+2)\) 且 \(y_i^4\le16+4L_4\)。由 \(F(33/2)\ge X\) 及对数上界，
\[
 2E\le F(32)-X
 =\sum_i y_i(y_i-1)^2\sum_{k=0}^{29}(30-k)y_i^k
 \le465(16+4L_4)^7 L_4 .
\]
每项先用 \(y_i+2\) 支付最高一次幂，再剩 28 次。由此
\[
 \boxed{ E\le C W(1+W)^{29/3}\le C' D(1+D)^{15}. }
 \tag{9}
\]
总幂分别为 \(32/3\) 与 \(16\)。对任意 \(H\ge X\)，\(W_H\ge W\)，因为 \(\sqrt X\operatorname{Tr}A_4^3\ge1\)。这一方向无需 T9。

## 3　用原核正列替代未知的低窗基

有限格上可令 \(Q=I\)，或令 \(Q\) 为三根空间边上全部真实平移的群平均。后一种把核投到真格三维全零。两者均保正且与 \(B\) 交换。记 \(B_Q=QB\)，\(\tau=\operatorname{Tr}(I-Q)B\)。以下估计在每张格上成立，常数不依赖格、秩或层。反向取限时才需处理 \(\tau\)。

令 \(N=\lfloor H+1/2\rfloor\)。任选非负整数 \(b\)、正整数 \(m\) 满足
\[
 H(2/3)^{2m}\le 1+b .
 \tag{10}
\]
可以取 \(b=\lfloor H/2\rfloor,\ m=1\)，直接用原核列。也可取 \(b=0,\ m=\max(1,\lceil\log H/\log(9/4)\rceil)\)，列数降到 \(N\)。复合只积同盒核的副本。无需在原场另造一只随 \(H\) 变长的圆。

对至多 \(N+b\) 个片配置 \(x_i\) 取非负列
\[
 f_i=B_Q^m(\cdot,x_i),\qquad
 G_d=\left[B_Q^{2m+d}(x_i,x_j)\right]_{ij},\quad d=0,1,2 .
\]
依赖列可先删去，以下 \(G_0\) 非奇异。记 \(U=\operatorname{span}\{f_i\}\)，\(l=\dim U,\ n_*=\min(l,N)\)。令 \(\lambda_i\) 为 \(G_1 v=\lambda G_0 v\) 的降序特征值，定义两个可验读数
\[
 \mathcal C_U= H-2\operatorname{tr}[(G_0+G_1)^{-1}G_2],\qquad
 \mathcal L_U= H+\frac{n_*}{2}-\frac32\sum_{i=1}^{n_*}\lambda_i .
 \tag{11}
\]
空表两者取 \(H\)。有
\[
 \boxed{\quad D_H\le\mathcal R\le\mathcal C_U\le\mathcal L_U,\qquad
    \exists\ U:\quad\mathcal L_U\le C(D_H+\tau).\quad}
 \tag{12}
\]
存在性还可改成下面指定概率下的平均上界。两种检验只需对减项给下界。第二种用正列张成的空间，可在其中作带符号线性组合。第一种只解正定线性方程，无需谱分解。没有推出这些正列近乎不交。

**任意表都给上界。** 以 \(T\) 表示从系数到列的矩阵算子。把 (7) 限制到 \(L=TY\)，最优 \(Y=(G_0+G_1)^{-1}T^*B\)，代回即得 \(\mathcal C_U\)。继续限制到 \(L=P/2\)，其中 \(P\) 为 \(U\) 内秩 \(n_*\) 的正交投影，则
\[
 \mathcal J(P/2)
 =H+\tfrac12 n_*-\tfrac32\operatorname{Tr}(PB)
 =\tfrac34\|B-P\|_{\rm HS}^2+\tfrac14(H-n_*).
 \tag{13}
\]
在 \(U\) 内取 \(B\) 压缩的前 \(n_*\) 根便使 (13) 最小，等于 \(\mathcal L_U\)。而且 \(\mathcal C_U\) 受控本身已使 \(l\ge H-C\mathcal C_U\)。事实上写 \(K=B^2/(1+B)\)，则
\(\mathcal C_U-\mathcal R=2\operatorname{Tr}[(I-P_{(I+B)^{1/2}U})K]\)。
在 \(s\ge3/4\) 的谱上 \(K\ge9/28\)，该段有 \(H+O(D_H)\) 份，见下一段取 \(Q=I\)。任一秩 \(l\) 投影在此段最多覆盖 \(l\) 份。

**先控可用中心维数。** 取 \(B,Q\) 的共同谱基。记
\[
 A=\{j:Q_j=1,\ s_j\ge3/4\},\quad k=|A|,\quad
 M=\{j:Q_j=1,\ 1/2<s_j<3/4\},\quad
 W_-=\{j:Q_j=1,\ 0<s_j\le1/2\}.
\]
\(P_A\) 是 \(A\) 的谱投影。用 \(\Delta=D_H+\tau\)，有
\[
 |k-H|+\#M+\sum_{W_-}s_j^2+\|B-P_A\|_{\rm HS}^2\le C\Delta,\qquad
 k\le16H/9 .
 \tag{14}
\]
的确，\(s<3/4\) 时 \(s\le C s(\sqrt s-1)^2\)，\(s\ge3/4\) 时 \((s-1)^2\le5s(\sqrt s-1)^2\)。暂不删 \(Q_j=0\)，把 \(s^2-1_{\{s\ge3/4\}}\) 减去 \(2(s^2-s)\)，得到低侧的 \(2s-s^2\) 或高侧的 \(-(s-1)^2\)。求和并用 (3) 给全表计数差。删去的高侧个数至多 \(4\tau/3\)，相应的 \(\sum s^2\) 用 \(s^2\le4s+4s(\sqrt s-1)^2\) 支付。由此得 (14)，未用 S1。

**按 Gram 行列式选列。** 取 \(l=\min(N+b,\operatorname{rank}B_Q)\)。在 \(l\) 个点上按 \(\det G_0\) 乘积 Haar 加权归一。记 \(S\) 为从 \(Q_j=1,s_j>0\) 的谱根中取 \(l\) 份的随机子集，概率正比 \(\prod_{j\in S}s_j^{2m}\)。两个抽样的关系是
\[
 \int\det G_0\,d\mathbf x=l!\sum_{|S|=l}\prod_{j\in S}s_j^{2m},
 \qquad
 \mathbb E_{\mathbf x}\operatorname{Tr}[(I-P_U)P_A]
   =\mathbb E_S|A\setminus S| .
 \tag{15}
\]
求和仅及上述可选根。将列按谱基展开，Gram 行列式为所有 \(l\) 阶子式模方和。每组归一基函数行列式的模方积分是 \(l!\)。可先截有限行，再对非负和取限。总量有限，因为 \(\sum s_j^{2m}<\infty\)。把第 \(j\) 个谱坐标乘 \(\sqrt t\)，两边积分都是 \(t\) 的一次多项式。在 \(t=1\) 的导数，一侧给 \(\det G_0\langle e_j,P_U e_j\rangle\)，另一侧只留 \(j\in S\)。依赖列在正缩放下仍依赖，因此也可直接对一次多项式作差。相加得 (15)。\(l=0\) 用空行列式约定。

**弱根与漏根交换。** 若 \(l=\operatorname{rank}B_Q\)，所有可选根已选满。否则 \(l=N+b\)，记 \(u=|A\setminus S|,\ w=|W_-\cap S|\)。由 (14) 及 \(N\) 是最近整数，
\[
 w\ge u+b-C\Delta .
\]
若 \(j\in A,i\in W_-\)，互换二者得到
\[
 \Pr(j\notin S,i\in S)
   =(s_i/s_j)^{2m}\Pr(j\in S,i\notin S)
   \le 4(2/3)^{2m}s_i^2 .
\]
故由 (10)、(14)
\[
 \mathbb E(uw)\le4k(2/3)^{2m}\sum_{W_-}s_i^2\le C(1+b)D_H .
\]
这里最后的弱根和只需 \(R_H\)。在 \(u>2C\Delta\) 上 \(w\ge u/2+b\)，且整数 \(u\ge1\)，故 \(\mathbb E u\le C'\Delta\)。这是允许在列数与复合次数之间调整的步骤。

**转回最优有限投影。** 对任一抽到的 \(U\)，写 \(v=\operatorname{Tr}[(I-P_U)P_A]\)。令 \(P'\) 投到 \(P_U\operatorname{ran}P_A\)。有 \(P'P_A=P_UP_A\)，故 \(k-v\le \operatorname{rank}P'\le k\)，\(\|P'-P_A\|_{\rm HS}^2\le2v\)。在 \(U\) 内增删至秩 \(n_*\)，得到 \(P\)。因 \(k\le\operatorname{rank}B_Q\)，本次取的 \(l\) 保证 \(|n_*-k|\le|N-k|\le2|H-k|\)，所以
\[
 |H-n_*|\le C\Delta,\qquad
 \|P-P'\|_{\rm HS}^2\le C\Delta+v,\qquad
 \|B-P\|_{\rm HS}^2\le C(\Delta+v).
\]
代入 (13)，按 (15) 取均值即得 (12)。特别地，若 \(H=X\)，允许取全部方向，则在有限格上已得到期望不超过 \(CD\) 的正列证书。

### 不选列也不求逆的非负积分

仍取 (10) 及上述 \(l\)。以线性项系数与常数项的比代替 (11) 中的单张表，
\[
 \mathcal Z_l(t)=\int\det(G_0+G_1+tG_2)\,d\mathbf x,\qquad
 \boxed{\quad D_H\le H-2\frac{\mathcal Z_l'(0)}{\mathcal Z_l(0)}
               \le C(D_H+\tau).\quad}
 \tag{16}
\]
格上可在 \(0,\ldots,N+b\) 内取使常数项为正的最大 \(l\)，空表常数为 1。矩阵是 Gram 和，逐点多项式系数均非负。因而 (16) 用两个非负积分，不必对接近奇异的单表求逆。没有要求这些积分的相对误差容易控制。

具体地，置 \(d_j=s_j^{2m}(1+s_j)\)，\(\kappa_j=s_j^2/(1+s_j)\)。由 (15) 同一展开，
\[
 \mathcal Z_l(t)=l!\sum_{|S|=l}\prod_{j\in S}d_j(1+t\kappa_j).
\]
因此 (16) 中项等于 \(\mathcal R+2\mathbb E\sum_{j\notin S}\kappa_j\)，其中抽样权改为 \(\prod_{j\in S}d_j\)，漏项包括所有 \(Q_j=0\)。上述交换比多出 \((1+s_i)/(1+s_j)\le1\)，故仍有 \(\mathbb E|A\setminus S|\le C\Delta\)。在 \(A\) 外用 \(\kappa_j\le s_j^2\) 和 (14)，在 \(A\) 内对 \(s_j\le4\) 用 \(\kappa_j\le4\)，对 \(s_j>4\) 用 \(\sum_{s_j>4}s_j^2\le4R_H\)。合并 (4) 即得 (16)。按 \(\det(G_0+G_1)\) 加权的 \(\mathcal C_U\) 均值也恰是该中项，这里与 (15) 是两种抽样权。

## 4　全零、限序及反查

* 实表上 (4)–(5) 仅用 [#87 INTEGER](../../2026-12-13/physical-shift87/INTEGER.md) 和 T9 的标记输入。若在实际格上只准用三维精确全零的正列，另用 [#87 ALIAS](../../2026-12-13/physical-shift87/ALIAS.md) 和 [READOUT §3](../../2026-12-13/physical-shift87/READOUT.md) 的相容偶格、固定正紧形状界及联合簇收敛。在固定层先截孤立有限能簇，尾端 \(\sum s_j\) 由较短的固定热时长一致控制，再取原两限，得到 \(\tau\to\tau_0\)（取 \(H=X\) 或收敛的格上 \(H\)）。仅有固定有理角的整数性时，可在格上改取固定分母平移子群平均，先取两限再送分母无穷，此时格上只读余类零。两种前件不混用。
* 各张格上 \(H\ge X_{\rm lat}\)。证书上端沿原两次上极限读，不要求列的点态极限、矩阵逆的一致条件数或行列式抽样效率。反向取 \(H=X_{\rm lat}\)，(12) 逐格成立，有限格可依本格 \(H\) 取整。压回每个固定物理层时，\(D,E,W\) 由普通标量迹收敛。按 (2)、(3)、(6)、(9)、(12)，存在全尾一致有界的选列证书与原来两项费用全尾有界等价。若只在间隔有界的无穷层列有界，另接 [#117 WT1](../physical-weighted117/README.md) 的前提。未用裸格全层上确界。
* \(X\) 的上端仍须另付。有限格可用连续 \(A_2\) 的对角积分。单有两核 Hilbert–Schmidt 误差不足以支付。即使全零，若把 \(q\) 在所选根表重归一，(4)、(11) 的充分方向也失去依据。

**幂次与逐列代价。** 按 [P2window438 §4](Window.md) 的体积表取 \(Z(t)=1+M r^{-t},\ r>1\)，其中 \(M\) 为正整数。两向同谱，\(s_1=br,\ s_{2,\ldots,M+1}=b,\ b=(M+r)/(M+r^2)\)，\(H=X\)。在计数测度上以常数向量的秩一投影 \(P_c\) 实现 \(B=bI+b(r-1)P_c\)，每个正幂都逐点非负。由对称性 \(U_X=XW/(2X+W)\)。若 \(r\to\infty,\ r^{32}=o(M)\)，
\[
 D\sim r^2/2,\qquad U_X\sim W/2\sim r^3/2,\qquad E\sim r^{32}/2 .
\]
的确，对 \(G(3)=b^{3/2}(M+r^{3/2})\)、\(X=b(M+r)\)、\(\operatorname{Tr}B^3=b^3(M+r^3)\) 展开到 \(1/M\) 的一次项即可。\(E\) 用 \(\log(1+r^t/M)\) 的首项。故 (9) 两个幂次在此正谱族均不能下降，(6) 中逐列和相对 \(D\) 的 \(3/2\) 总幂也可达到。保留真整数重数、全零标记、共同体积和正半群，未给出局域 Wilson 作用。

**漏掉第一向的危险。** 另令 \(r=t^2,\ M=t^3,\ t\to\infty\) 为整数。两向首概率都是 \(t/(1+t)\)，故两个开根核距 \(P_c\) 的 Hilbert–Schmidt 范数均趋零。但 \(X\sim t^2\)，\(\sum q_j^{3/4}\to2\)，\(D\sim X\)，由 (2) 得 \(E\to\infty\)。这也排除了只检查 \(q\) 的高概率单列纯度。

**复算。** 在本目录运行

    python3 -IB kernelcheck.py

只用标准库，不写文件。有限例核对两次方形比较、首根校准、Gram 行列式选列、矩阵压缩、全零投影、幂次及本地链接。结论仍是 P2 的条件验收与同盒等价改写。没有证明原作用通过检验、排除全零堆积、得到有限纵长 32 或推出指定相正隙。
