# 原方环上沿对角线排列的反对称插入

本页完全在有限格上。取十月原酉表示、非负裸参数、积 Haar 及正向面权。固定两个不同的轴 \(x,y\)。全部其他轴的周期仍为 \(N=RD\)，\(D=a^{-1}\)，\(4\mid R\)。两轴平面取周期向量时都以**格步**计。记

* \(\mathcal Z_\square\) 为原正方周期 \((N,0),(0,N)\) 的未归一配分函数。
* \(\mathcal Z_\diamond(b)\) 为周期 \((b/2,b/2),(N,-N)\) 的未归一配分函数，\(b\) 为正偶数。以下只用不会造成局部面自重合的大周期。
* \(Z(s)\) 为三个原空间周期、同一裸参数的轴向转移在物理长度 \(s\) 的迹，转移已按最大特征值归一。写 \(S(s)=\log Z(s)\)。

两种几何的桥是同体积量
\[
       \Gamma=\log\mathcal Z_\diamond(N)-\log\mathcal Z_\square .
       \tag{1}
\]
本页证明
\[
 0\le \Gamma\le 2S(R/2)-S(R),\qquad
 \log\mathcal Z_\diamond(N/2)-\tfrac12\log\mathcal Z_\square
       \le 2S(R/4)-\tfrac12 S(R).                                    \tag{2}
\]

## 1　穿镜面的原面价

记 \(u=x+y,\ j=x\)。先将 \(j\) 作为周期 \(N\) 的标号，把 \(u\) 沿圆展开。第 \(u\) 层内只保留另外两向的边 \(V_u\)，通往下一层的 \(x,y\) 边依次记为 \(A_u(j),B_u(j)\)。两边分别使 \(j\) 加一和不变。未写出的两向坐标保持原标号。将第 \(u-1\) 层起的一个 \(xy\) 面写为
\[
 C_{u-1}(j)=A_{u-1}(j)^{-1} B_{u-1}(j),\qquad
 D_u(j)= B_u(j+1)A_u(j)^{-1}.
\]
两者都从第 \(u\) 层的 \(j+1\) 走到同层 \(j\)。原实迹为
\(\operatorname{ReTr}(\rho(C_{u-1})^*\rho(D_u))\)，由循环移动因子得到。故整个穿镜面价是实 Hilbert 空间内积
\[
 e^{-\beta+(\beta/d)\operatorname{ReTr}(\rho(C)^*\rho(D))}
         =\langle\phi(C),\phi(D)\rangle,\qquad \|\phi(C)\|=1 .
\]
取实化矩阵元向量的指数张量幂级数即可。所有穿镜面各取一份，再取张量积 \(\Phi\)。这一步不要求边界有正密度的隐藏变量，也不要求每个特征向量的坐标非负。

第 \(u\) 层的空间为层内积 Haar 的 \(L^2\) 张量上述实特征空间，必要时复化。由第 \(u\) 层到第 \(u+1\) 层的块核，按左端为行来写，是
\[
 \mathcal T_u(V,V')=
 \int W(V,V',A,B)\,
       |\Phi(D_u)\rangle\langle\Phi(C_u)|\,dA\,dB .
\]
\(W\) 含本步介于两层的全部非 \(xy\) 面，两端各带层内面权的平方根。紧群上为有界 Hilbert–Schmidt 核。相邻块相乘恰还原全部面权。整带插入实有界函数时按整条路径积分，带内函数可以跨许多层。端点特征仍保留，故整带核也为 Hilbert–Schmidt。闭合时由内积收缩还原原面价，有限积上的积分和收缩可由特征范数为一及有界性直接交换。

为核对反射，改用切向坐标 \(v=j-u/2\pmod N\)。偶层取整数网格，奇层取半整数网格。反射
\[
       \vartheta_c(x,y)=(c-y,c-x)
\]
保持 \(v\)，把 \(u\) 变成 \(2c-u\)。当 \(c=u\) 时，下一层的 \(j'\) 反射到前一层 \(j'-1\)。出边 \(B_u(j+1)\) 变为 \(A_{u-1}(j)^{-1}\)，\(A_u(j)^{-1}\) 变为 \(B_{u-1}(j)\)。这正把 \(D_u\) 变为 \(C_{u-1}\)。其余面权及积 Haar 也保留。故带反射对应核的伴随；两个相邻未插入步的积，从偶层回到偶层，是同一非负自伴迹类算子 \(L\)。从奇层开始亦可平移原点。

回绕时有一项不可删去。原方环的法向周期 \(N\) 使 \(v\) 改变半个周期。记切向平移 \(N/2\) 为酉对合 \(P\)，则
\[
      \mathcal Z_\square=\operatorname{Tr}(P L^{N/2}),
 \qquad \mathcal Z_\diamond(b)=\operatorname{Tr} L^{b/2}.              \tag{3}
\]
这是由于正方环的另一周期可取 \((N,-N)\)。\(P\) 作用在**整个**层上，穿镜特征也随指标平移。由 \(L\ge0\) 得 (2) 左端。

对 \(b=N,N/2\)，斜环沿 \(x\) 轴可看成 \(y\) 周期 \(2N\)、时长 \(b/2\) 步、带 \(y\) 平移的迹。因为两个周期向量的整数线性组合中，第一坐标为零时另一坐标所成的子群恰为 \(2N\mathbb Z\)。原轴向转移为非负自伴，去掉酉平移给上界。再换到 \(y\) 轴，对长 \(2N\) 步的迹用 \(\operatorname{Tr}H^2\le(\operatorname{Tr}H)^2\)。得到
\[
 \mathcal Z_\diamond(b)\le
    \mathcal Z_{\rm rect}(b/2,2N)\le\mathcal Z_{\rm rect}(b/2,N)^2 .
\]
右端每个矩形的转移都可改在 \(x\) 轴，截面恢复原三个周期。其最大本征值的幂在 (2) 中恰好消去。以上都用真实有限格转移，[正性推导](../many54/README.md)只用原面价、时间边积分和层内半权。

## 2　反对称压力

取偶格步 \(w>0\)，\(p\ge1\)，\(r=N-2wp\) 为非负偶数，\(r\le N/2\)。在 \(u\) 圆上排列 \(p\) 条相邻宽 \(2w\) 的带，各轴向链接及其端点按实际支架归带。第 \(i\) 带中线 \(u=c_i\) 取站点镜面，令 \(G_i\) 为左半带开内部的任意实函数，\(|G_i|\le1\)，可读整条切向周期。带起点取偶层。置
\[
      V=\sum_{i=1}^p(G_i-\vartheta_{c_i}G_i),\qquad
      H_r=(1-r/N)\Gamma+(4r/N)S(R/4).
\]
则对所有实 \(\lambda\)
\[
 \boxed{\qquad
        \log E_\square e^{\lambda V}
             \le p\log\cosh(2\lambda)+H_r
             \le 2p\lambda^2+H_r .
 \qquad}                                                            \tag{4}
\]
特别地，原律绝对连续的任意 \(\nu\) 都满足
\[
            |E_\nu V|/p\le
            \sqrt{8\,[D(\nu\Vert\mu_\square)+H_r]/p}.                 \tag{5}
\]

证明。记左半带插入 \(e^{\lambda G_i}\) 的核为 \(B_+\)，插入 \(e^{-\lambda G_i}\) 的为 \(B_-\)。整带核正是 \(K=B_+ B_-^*\)。设 \(E=(B_++B_-)/2,\ O=(B_+-B_-)/2\)。有
\[
 \|K\|_p\le
       \tfrac12\|B_+^*B_++B_-^*B_-\|_p
       \le \|E\|_{2p}^2+\|O\|_{2p}^2.                               \tag{6}
\]
这里及下文使用 Schatten 范数。首步可从分块 Gram 阵 \(H=[B_+\,;\,B_-][B_+\,;\,B_-]^*\) 直接推出，其中方括号表示竖向堆叠。令 \(J=\mathrm{diag}(1,-1)\)，有 \(H-JHJ\le H\)。左边的正谱是 \(2K\) 的非零奇异值，右边的非零谱是 \(B_+^*B_++B_-^*B_-\) 的非零谱。逐指标极小极大即得。只把两半带的范数相乘会遗失一阶抵消。

交替取 \(2p\) 个半带和相应伴随，闭合后各穿镜面权都已恢复为实正数。由于相应插入分别是 \(\cosh(\lambda G_i)\) 和 \(\sinh(\lambda G_i)\)，路径积分给
\[
       \|E\|_{2p}^{2p}\le(\cosh\lambda)^{2p}\mathcal Z_\diamond(2wp),
 \quad \|O\|_{2p}^{2p}\le(\sinh\lambda)^{2p}\mathcal Z_\diamond(2wp).
\]
没有对未收缩的特征坐标逐项取绝对值。由 (6)，整带每份只付
\(\cosh(2\lambda)\mathcal Z_\diamond(2wp)^{1/p}\)。
最后的空段与酉扭转的算子范数至多
\(\mathcal Z_\diamond(N)^{r/N}\)。在迹中用 Schatten Hölder，得
\[
 E_\square e^{\lambda V}\le
    (\cosh(2\lambda))^p
       \mathcal Z_\diamond(N-r)\mathcal Z_\diamond(N)^{r/N}
/\mathcal Z_\square .
\]
\(b\mapsto\log\operatorname{Tr}L^{b/2}\) 在所用区间凸。把 \(N-r\) 插在 \(N/2,N\) 之间再用 (2)，就得到 (4)。最后用相对熵变分上界并对 \(\lambda\) 优化，得到 (5)。\(\lambda=0\) 处的真实压力严格为零，(4) 的常数项是比较损失。

若只取普通轴的反对称插入，整个论证从层内积 Haar 空间直接开始，无需穿镜特征及酉扭转。能整除时 \(H_r=0\)。对角线的重要性在于它能把第一轴上分居两半面的两臂一起搬进同一半面。
