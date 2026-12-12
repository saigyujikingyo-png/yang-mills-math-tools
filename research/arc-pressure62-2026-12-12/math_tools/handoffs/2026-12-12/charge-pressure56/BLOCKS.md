# 保持时间周期的空间分块与协变行列式

本稿证明[热迹稿 (4)](README.md) 的双向误差。所有积分均在四维原群、原格距、同一 \(\beta\) 上。只在空间分块，故保留了时间周期不同所产生的行列式差。字母 \(C,c\) 表示仅依赖群和给定表示的正常数，可逐行改变。

## 1. 尺度和单面尾部

记 \(s(U)=1-\operatorname{ReTr}\rho(U)/\dim\rho\)，实 Lie 代数以给定矩阵的归一 Frobenius 内积取正交坐标，Haar 概率测度在指数坐标的零点密度为 \(j_G\)，令
\[
 a_G=\log j_G+\tfrac g2\log(2\pi).
\]
闭矩阵群是紧 Lie 群。由给定表示忠实，\(s\) 的唯一零点为单位元，且在单位元附近
\[
 s(e^X)=\tfrac12 |X|^2+O(|X|^4),\qquad
 d(e^X)=j_G \exp[O(|X|^2)]\,dX .
\]
后式使用反演保持 Haar，密度的一次项为零。伴随变换为正交变换，包括不连通群的各分支。零维群按 \(j_G=1/|G|\) 理解，空行列式等于一。

令 \(z_\alpha=\int e^{-\alpha s(U)}\,dU\)。任一原基本面 \(p\) 满足
\[
     E_\beta e^{\beta s(U_p)/2}\le z_{\beta/2}^{-1},\qquad
     \Pr_\beta(\beta s(U_p)>H)
         \le C(1+\beta)^{g/2} e^{-H/2}.                               \tag{1}
\]
确实，\(k=e^{-\beta s/2}\) 是正定中心函数，\(k-z_{\beta/2}\) 也正定，所以 \(k^2-z_{\beta/2} k\) 正定。沿面上一个空间方向读转移，把该面所在那一步的对应电边核由 \(k^2\) 换成 \(k\)。其余电边保持，规范平均与各边中心卷积对易，两侧夹相同磁权。单步的算子序随后与其余各步的正幂配迹，得到第一式。最后用单位元小球 \(z_{\beta/2}\ge c(1+\beta)^{-g/2}\)。这里不需要所有特征标乘子随 \(\beta\) 单调。

取 \(H=A_G\log(2+\beta)\)，\(A_G\) 充分大，记
\[
 d=\sqrt{H/\beta},\qquad r=\lfloor c_0 d^{-1/2}\rfloor,\qquad
       3\le n\le r .
\]
先固定充分大的 \(A_G\)，再选充分小的 \(c_0\)，下文只考虑充分大的 \(\beta\)。特别是 \(d r^2\le c_0^2\)，\(r d\to0\)。将三个空间方向分别分成边长在 \([r,2r]\) 的整数区间，周期末端也切开，时间保持整个 \(n\) 周期。每块格数写为
\[
   q\times q_2\times q_3\times n,\qquad
   p=q_2q_3n,\qquad v=q p .
\]
\(q\) 是第一空间轴的长度，\(p\) 是一个横截面的点数。设 \(N=nV\)，则 \(\sum v=N\)，\(\sum p\le N/r\)。

称块好，若内部每个基本面都满足 \(\beta s(U_p)\le H\)。由 (1) 及每块至多 \(6v=O(r^4)\) 个面，坏块所占格点的期望比例至多 \(1/(2r)\)。因此总权至少一半的构型，其坏块格点总数至多 \(N/r\)。只对这些构型积分，乘 2 给 \(Z^{\rm raw}\) 的上界。可对坏块名单求和，至多 \(2^{N/r^3}\) 份。对每份删除所有跨块作用和坏块作用，剩下的是各好块上带好面条件的自由空间积分之积。足够逐块证明
\[
 \log Z_{\rm good}\le v\,[3a_G-\tfrac{3g}{2}\log\beta-gI_n]
                                      +C(v/r)\log(2+\beta).             \tag{2}
\]
略去坏块的共同主项至多损失 \(C(N/r)\log(2+\beta)\)。没有假定原格中每个面同时良好，也没有把截断后各面的核当作正定核。

## 2. 好块的逐线坐标

在好块内将第一轴的全部 \(q-1\) 层链接置为单位。它们组成互不相交的链，逐链从一端解规范，规范不变的积分仍是其余边的积 Haar。记 \(h=0,\ldots,q-1\) 为第一轴坐标。横向格为两个自由空间方向和一个时间圆，横向边集合记为 \(\mathcal E\)，\(|\mathcal E|=3p+O(p/r)\)。对每条横向边 \(e\)，轴向面变为 \(U_{h+1,e}U_{h,e}^{-1}\) 的共轭或逆，故相邻项相距 \(O(d)\)。

给每条线选一个背景 \(B_e\)，使
\[
 U_{h,e}=\exp(X_{h,e}/\sqrt\beta)B_e,\quad
 |X_{h,e}|\le C r\sqrt H,\quad
 |\bar X_e|\le C\sqrt H,\qquad
 \bar X_e=q^{-1}\sum_h X_{h,e}.                                       \tag{3}
\]
所需背景可取自一个每边至多 \((C\sqrt\beta)^g\) 个点的固定网，常数也可计及分支个数。具体地先以 \(U_{0,e}\) 为基点取
\(Y_h=\sqrt\beta\log(U_{h,e}U_{0,e}^{-1})\)。由 \(rd\to0\)，这些对数均存在且 \(|Y_h|\le Cr\sqrt H\)。取 \(\exp(\bar Y/\sqrt\beta)U_{0,e}\) 的 \(\beta^{-1/2}\) 近似网点。局部乘积对数的二阶余项给
\[
 X_{h,e}=Y_h-\bar Y+O(1+r^2H/\sqrt\beta)=Y_h-\bar Y+O(\sqrt H).
\]
于是 (3) 成立。覆盖数来自紧 Lie 群的有限坐标图。有限群可取整个群。对所有网点求和的对数代价为 \(O(p\log(2+\beta))\)。

背景的每张内部横向面满足
\[
                |\log B_f|\le C d .                                   \tag{4}
\]
先由 (3) 与任一层的好面条件知 \(|\log B_f|\le Crd\)。将 \(U_{h,f}\) 的四边乘积分解成四个扰动的指数和 \(B_f\)。各扰动是 \(\pm X_{h,e}/\sqrt\beta\) 的正交变换，变换只依赖 \(B\)。在原点展开乘积对数，一次项为 \(\log B_f\) 加上述四项之和，余项 \(O(r^2d^2)=O(d)\)。对 \(h\) 平均，(3) 使四项平均均 \(O(d)\)，而 \(|\log U_{h,f}|\le Cd\)，得 (4)。

记横向方向为 \(\alpha,\gamma\)，令
\[
   T_\alpha u(z)=\operatorname{Ad}(B_{z,\alpha})u(z+\alpha),\quad
   D_\alpha=T_\alpha-I,\qquad
   (\mathcal C_B X)_{\alpha\gamma}
             =D_\alpha X_\gamma-D_\gamma X_\alpha .
\]
先只在内部横向方格上使用这些差。设 \(F_f=\sqrt\beta\log B_f\)。对横向与轴向面分别有
\[
 \begin{split}
  \sqrt\beta\log U_{h,f}
       &= F_f+(\mathcal C_B X_h)_f+R_{h,f},\\
  \sqrt\beta\log (U_{h+1,e}U_{h,e}^{-1})
       &= X_{h+1,e}-X_{h,e}+R_{h,e},\\
  |R|&\le C\beta^{-1/2}\left(H+\sum_{\rm face}|X|^2\right)\le C\sqrt H .
 \end{split}                                                          \tag{5}
\]
例如 \(\alpha,\gamma,-\alpha,-\gamma\) 的反向两项精确线性系数分别包含
\(-\operatorname{Ad}(B_f B_{z,\gamma})\) 和 \(-\operatorname{Ad}(B_f)\)。去掉 \(B_f\) 产生 \(O(d|X|)\)，由 (4) 及二次不等式落入 (5)。其余余项由有限个局部乘积的二阶 Taylor 界给出。最后一界用 \(dr^2\le c_0^2\)，常数可对 \(0<c_0\le1\) 统一。

实际对数乘 \(\sqrt\beta\) 至多 \(C\sqrt H\)，故用 (5) 两个主项的平方和的一半替换作用，绝对误差至多
\[
                    C d\big(vH+\textstyle\sum |X|^2\big).
\]
这是对每个面以两向量长度之和乘差来估计。Haar 对数密度余项也落在同一界内。写 \(X_h=\bar X+Y_h\)，\(\sum_h Y_h=0\)。在线性作用中
\[
 \sum_h\|F+\mathcal C_B X_h\|^2
       =q\|F+\mathcal C_B\bar X\|^2+\sum_h\|\mathcal C_B Y_h\|^2 .
\]
舍去第一项，余项里的 \(q\sum|\bar X|^2\le C vH\)。正交分解用 \(\sqrt q\,\bar X\) 作均值坐标，其积分体积由 (3) 至多 \(\exp(Cp\log(2+\beta))\)。这一步避免了把任意背景当作单位元，也避免了对含线性源的高斯作负质量平移。

## 3. 横向带背景的行列式下界

在每条线上去掉常模，第一轴链的非零 Neumann 特征值为
\[
       s_j=4\sin^2(\pi j/(2q)),\qquad 1\le j\le q-1 .
\]
记 \(A_B\) 为 \(Y\) 的二次型矩阵，各块是 \(s_j I+\mathcal C_B^*\mathcal C_B\)。有
\[
      A_B\succeq c r^{-2} I,\qquad
      \operatorname{Tr} A_B^{-1}\le C p\sum_j s_j^{-1}\le C p r^2 .
\]
因此取 \(c_0\) 足够小，\(A_B-CdI\succeq A_B/2\)。代入此负扰动后的对数行列式至多减少 \(C d p r^2\le Cp\)。余下需证
\[
                      \log\det A_B\ge 2g v I_n-Cp\log(2r).            \tag{6}
\]

**边界与曲率。** 暂把横向两个空间方向补成周期。补边的 \(B\) 可取单位，跨缝处曲率无须小。固定 \(s=s_j\)，给缺边补上 \(sI\) 后，从原 \(\mathcal C_B^*\mathcal C_B\) 到周期矩阵只改动 \(O(p/r)\) 个边或面。矩阵差的秩至多 \(Cp/r\)，两端谱都在 \([s,C]\) 内。交错原理说明对数行列式差至多 \(C(p/r)\log(2r)\)，已计入补维成本。下文在周期上计算。

此时 \(T_\alpha\) 是正交算子。令 \(\nabla u=(D_\alpha u)_\alpha\)，\(\Delta_B=\nabla^*\nabla\)。写
\[
   L_B=\mathcal C_B^*\mathcal C_B+\nabla\nabla^*
                   =\operatorname{diag}(\Delta_B,\Delta_B,\Delta_B)
                         +E_{\rm small}+E_{\rm seam}.
\]
对角恒等是 \(D_\alpha D_\alpha^*=D_\alpha^*D_\alpha\)。非对角为
\([D_\alpha,D_\gamma^*]=[T_\alpha,T_\gamma^*]\)，即同终点两条路径的正交平移之差。由 (4)，在内部方格其算子范数至多 \(Cd\)，各行列有界个非零块。跨缝项只占 \(O(p/r)\) 个行列。成对保留共轭项可使两项自伴，故
\[
           \|E_{\rm small}\|\le Cd,\qquad
           \operatorname{rank} E_{\rm seam}\le Cp/r .
\]
去掉接缝项后的 \(sI+L_B\) 仍以 \(sI/2\) 为下界，因 \(s\ge c/r^2\) 且 \(c_0\) 足够小。完整 \(sI+L_B\succeq sI\)。再次用交错及有界扰动得到
\[
 \log\det(sI+L_B)\ge
 3\log\det(sI+\Delta_B)-C p\,d/s-C(p/r)\log(2r).                       \tag{7}
\]

**保留两个极化。** 令 \(D=sI+\mathcal C_B^*\mathcal C_B\succeq sI\)。行列式恒等式及算子序给
\[
  \det(sI+L_B)=\det D\,\det(I+\nabla^* D^{-1}\nabla)
                  \le\det D\,\frac{\det(sI+\Delta_B)}{s^{gp}} .
\]
同一个带背景的标量行列式在分子和分母先抵消一次，故
\[
  \log\det D\ge
       2\log\det(sI+\Delta_B)+gp\log s
                         -Cp\,d/s-C(p/r)\log(2r).                      \tag{8}
\]
无需假定协变梯度落在协变旋度的核内。

令 \(\Delta\) 为横向周期格的普通标量 Laplace。对任意横向背景，
\[
                    \log\det(sI+\Delta_B)\ge g\log\det(sI+\Delta).
\]
事实上 \(W=6I-\Delta_B\) 是六个正交平移之和，\(\|W\|\le6\)。将 \(\log\det((s+6)I-W)\) 展开为收敛的迹级数。每个 \(\operatorname{Tr}W^k\) 为闭路的平行移动迹之和，每项至多 \(g\)。相应无背景闭路数是 \(\operatorname{Tr}(6I-\Delta)^k\)。非恒定项的系数为负，故得所述方向。

**合成。** 对 \(j\) 求和，\(\prod_{j=1}^{q-1}s_j=q\) 由正弦乘积给出，\(\sum d/s_j=O(1)\)。将轴向 Neumann 链改成周期链只加一条边，横向张量后秩差至多 \(p\)。给少掉的轴向常模补单位，给完整周期标量 Laplace 的唯一零特征值换成 1，各付秩至多 \(p\)。两矩阵非零谱均在 \([c/r^2,C]\) 中，故
\[
       \sum_j\log\det(s_j I+\Delta)
                  =\log\det{}'\Delta_{q,q_2,q_3,n}+O(p\log(2r))
                  = v I_n+O(p\log(2r)).
\]
最后一式按时间模固定，取三维空间 Riemann 和。远离原点，空间被积函数梯度至多 \(C/|p_{\rm mom}|\)，对网格直径 \(O(1/r)\) 的小格按壳求和，每站误差 \(O(1/r)\)。原点邻格的积分和删零后的样值贡献至多 \(O(r^{-3}\log(2r))\)，因 \(n\le r\) 时非零时间频率至少 \(c/r\)。这对所有时间模一致。代入 (8) 即证 (6)。

第 2 节各网点的 \(Y\) 积分现在可放宽到全空间高斯。共有 \(q|\mathcal E|=3v+O(p)\) 个 Haar 坐标，去均值后高斯积分维数为 \(3gv+O(p)\)。结合 (6)，局部 Haar 和高斯正常数合成 \(3v(a_G-g\log\beta/2)+O(p\log(2+\beta))\)。并且 \(d vH\le C(v/r)\log(2+\beta)\)。得到 (2)，完成整个原配分的上界。

## 4. 在同一几何上构造下界

在全格上同时固定各空间块内部的第一轴森林，跨块边仍自由。剩下的边中，只对横向边且两端的全部三个空间坐标都严格在本块内部者留变量 \(X_e\)，写 \(U_e=\exp(X_e/\sqrt\beta)\)。每个这样的边相邻的所有面均在块内。其余未固定的边全部限制到单位元半径 \(1/\sqrt\beta\) 的球内，数目 \(O(N/r)\)，Haar 代价的负对数至多 \(C(N/r)\log(2+\beta)\)。完全不含 \(X\) 的面只有 \(O(N/r)\) 个，每面作用已乘 \(\beta\) 后至多常数。

各块内把变量延拓为其余边均零的实 1-形式，\(D_0 X\) 是各面有向线性和。给同时含变量和球内受限边的面取权 2，其余取权 1，记
\[
       \langle X,A_0 X\rangle=\sum_f w_f |(D_0 X)_f|^2 .
\]
权 2 只涉及 \(O(v/r)\) 个面。每条活动横向边所在的第一轴线两端为零，轴向差的贡献完整保留，故
\[
 A_0\succeq c r^{-2}I,\quad \operatorname{Tr}A_0^{-1}\le C v r,
 \qquad (A_0^{-1})_{ee}\preceq C r I .
\]
最后一式从任一端沿轴相加并用 Cauchy 得到。与第 3 节 \(B=1\) 时的周期横向矩阵比较，把缺失边补单位，去掉的轴向常模也补单位。删边、边界改权、切面与补常模总秩为 \(O(v/r)\)。各矩阵上下谱界仍为 \(c/r^2,C\)。在平背景时 (7)、(8) 无误差且取等，因为差分对易，\(\mathcal C_1\nabla=0\)。同一行列式计算给
\[
              \log\det A_0=2g v I_n+O((v/r)\log(2r)).                   \tag{9}
\]

限制到
\[
          \max_e|X_e|\le C_1 r\sqrt H,\qquad
                    \max_f|(D_0 X)_f|\le C_1\sqrt H .
\]
按 (5) 的同一局部展开，实际乘积对数的线性部分等于 \(D_0 X\) 加至多四个有界球内项，后者只在混合面上出现。用 \(|a+b|^2\le2|a|^2+2|b|^2\) 仅处理这些面，便有块内作用上界
\[
         \tfrac12\langle X,A_0 X\rangle
              +C d\sum_e |X_e|^2+C d vH+C v/r .
\]
Haar 密度余项可并入同一界。取高斯精度 \(A_0+C'dI\)，对数行列式增量至多 \(C d v r=O(v/r)\)。每个 \(X_e\) 的方差上界为 \(Cr\)，每个 \((D_0 X)_f\) 的方差上界为 1，由 \(A_0\succeq D_0^*D_0\) 得到。一个块有 \(O(r^4)\) 个变量与面，故选固定 \(C_1\) 和充分大的 \(A_G\) 后，高斯质量至少一半在上述区域内。此处可先固定 \(C_1\) 和 \(A_G\)，再减小 \(c_0\)。限制损失逐块至多 \(\log2\)，与外部球内边的具体取值无关。结合 (9) 得
\[
   \log Z^{\rm raw}\ge
     N[3a_G-\tfrac{3g}{2}\log\beta-gI_n]-C(N/r)\log(2+\beta).
\]
和上界合成[热迹稿 (4)](README.md)。整个推导只估归一前两个配分的每站共同主项及误差，未在任意长时间上把单站误差直接乘长圆格数。
