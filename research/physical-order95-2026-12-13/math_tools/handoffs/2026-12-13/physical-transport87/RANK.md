# 只辨认匹配奇偶可控制热谱尾

[第 85 轮 REPLICAS (80)](../../2026-12-12/physical-cooling85/REPLICAS.md) 的读数使用排列后验概率的平方根。该页给过准确反例，在**一张给定的配对表**上仅知奇偶概率不足以恢复那一项。下面只使用总的奇偶辨别率。关键是对原圆全部配对表积分，再使用整个对径平方根核半正，而不对其中一张非主子表假定半正。

## 1　一次奇偶试验和普通低秩

设 \(P(dx,dy)=p(x,y)\,dx\,dy\) 为任意两端的联合律。参考取概率测度，后文的有限词表也可用计数测度。取 \(h\ge2\) 份独立样本，固定第一端次序。第二端按均匀偶排列打乱，或按均匀奇排列打乱。两种观测表的全变差为
\[
      \boxed{\displaystyle
       \mathcal P_h(P)=\frac1{h!}
      \int |\det[p(x_i,y_j)]_{i,j=1}^h|\,\prod_i dx_i dy_i .}     \tag{R1}
\]
这是对两个密度之差取绝对值积分的一半，故在 \([0,1]\)。它也等于真匹配后验的奇偶差绝对值之均值。各端分别作任意独立随机通道，\(\mathcal P_h\) 不增。两个单份联合律相距 \(\eta\) 时，\(\mathcal P_h\) 相差至多 \(2h\eta\)。

记 \(\Delta_h=h!\mathcal P_h\)，\(\Delta_1=1\)，\(e_r(p)\) 为实可分秩至多 \(r\) 的核对 \(p\) 的 \(L^1\) 最小误差下确界。允许符号，取一范数可积的单端因子。则
\[
 \boxed{\qquad
          e_r(p)\le\Delta_{r+1}^{\,1/r},\qquad
       \mathcal P_{r+1}(P)\le(r+1)e_r(p)(1+e_r(p))^{r}.
       \qquad}                                                      \tag{R2}
\]
右式将近似核代入行列式后其值为零，按每个排列的有序乘积逐项替换，独立积分即得。左式当 \(\Delta_j>0\)，以 \(j\) 行列的行列式绝对值作权取枢轴 \((X,Y)\)。用
\[
            p(x,Y)\,[p(X,Y)]^{-1}p(X,y)
\]
近似 \(p(x,y)\)。秩至多 \(j\)，误差的绝对值恰为添一行一列的绝对行列式除以枢轴绝对行列式。按权平均后，误差至多 \(\Delta_{j+1}/\Delta_j\)。退化枢轴无需采样，切片可积由 Fubini。取 \(1\le j\le r\) 的最小比值，以几何平均上端，即得。若某项为零就在首次出现时停止。

## 2　对径正核的反向量化

设 \(p(x,y)=A(x,y)^2\)，\(A\) 是实对称、**核逐点非负且算子半正**的 Hilbert–Schmidt 核，\(\sum_i\lambda_i^2=1\)，特征值降序。对径原圆正满足此条件。令
\[
               Q_r=\sum_{i>r}\lambda_i^2 .
\]
则有仅依赖 \(r\) 的显式有限常数，
\[
 \boxed{\displaystyle
        Q_r\ \le\ C_r\, e_r(p)^{1/[4(r+1)^2]}
             \ \le\ C'_r\,\mathcal P_{r+1}(P)^{1/[4r(r+1)^2]}.}    \tag{R3}
\]
反过来，
\[
        e_{r(r+1)/2}(p)\le2\sqrt{Q_r}.                             \tag{R4}
\]
故存在某个固定副本数使**总奇偶辨别率趋零**，与存在某个有限热谱编号后尾概率趋零等价。两个方向允许的有限编号不同。公式 (R4) 只需把 \(A\) 的前 \(r\) 项逐点平方，所得实秩至多 \(r(r+1)/2\)，误差由 Cauchy 即得。

### 2.1　先压下一个本征值

取 \(m=r+1,\ s=\lambda_m>0\)。令 \(\pi(x)=\int p(x,y)\,dy\)，在其正处置
\[
       v_i(x)=\lambda_i\psi_i(x)/\sqrt{\pi(x)}
               \quad(1\le i\le m),\qquad w=v\otimes v .
\]
\(\psi_i\) 为实正交归一本征函数。在 \(\pi=0\) 处取零。由行平方积分 \(\|v\|\le1,\|w\|\le1\)，\(\mathbb E_\pi vv^\mathsf T=\operatorname{diag}(\lambda_i^2)_{i\le m}\)。写
\[
      M=\mathbb E_\pi ww^\mathsf T,\qquad
      C=\int w(x)p(x,y)w(y)^\mathsf T\,dxdy .
\]
有 \(C\succeq M^2\)。事实上用正谱展开 \(A\) 并逐点平方。前 \(m^2\) 个有序指标的贡献为
\(M\operatorname{diag}((\lambda_i\lambda_j)^{-1})M\)，其余是半正外积之和。先作有限截断再按 \(L^2\) 收敛推出平方核在 \(L^1\) 收敛即可。任一实秩 \(r\) 近似在该测试下只给秩至多 \(r\) 的矩阵，算子范数误差至多其核一范数误差。故
\[
                         e_r(p)\ge\lambda_m(M)^2.
\]

取 \(m\) 个独立样本，以各 \(v,w\) 为列形成 \(V,W\)。Gram–Schmidt 的每个距离满足
\[
       {\rm dist}(v_i\otimes v_i,\operatorname{span}_{j<i} v_j\otimes v_j)
             \ge \|v_i\|\,{\rm dist}(v_i,\operatorname{span}_{j<i}v_j)
             \ge {\rm dist}(v_i,\operatorname{span}_{j<i}v_j)^2 .
\]
这里 \(v_i\) 临时指第 \(i\) 个样本列。第一步只在首张量因子投到此前各列的正交补。故 \(\det(W^\mathsf T W)\ge\det(V)^4\)。展开平方行列式并利用列独立，有
\[
  m!\,{\rm elem}_m(M)=E\det(W^\mathsf T W)
       \ge(E\det(V)^2)^2
       =(m!)^2(\det E_\pi vv^\mathsf T)^2
       \ge(m!)^2 s^{4m},
\]
其中 \({\rm elem}_m\) 为本征值的第 \(m\) 个初等对称函数。因 \(M\) 的迹至多一，
\[
           \lambda_m(M)\ge m!s^{4m}/\binom{m^2}{m},\qquad
           s^2\le\left(\binom{m^2}{m}/m!\right)^{1/(2m)}
                                                e_r(p)^{1/(4m)} . \tag{R5}
\]
\(s=0\) 时结论直接成立。

### 2.2　不能让许多微小项合成一批大尾

取秩 \(r\) 近似 \(p_*\)，误差 \(\epsilon\le1\)，\(0<\alpha\le1\)。零核也在允许秩中，大误差取平凡上端即可。由平均行误差，除去 \(\pi\) 概率至多 \(\epsilon/\alpha\) 的行，条件密度 \(p(x,\cdot)/\pi(x)\) 与 \(p_*(x,\cdot)/\pi(x)\) 相距一范数至多 \(\alpha\)。后者在至多 \(r\) 维的一范数半径 \(1+\alpha\) 球内。按不交半径 \(\alpha/2\) 球的体积比较，可取至多 \((5/\alpha)^r\) 个中心的 \(\alpha\) 网。把网点逐项换成正部，不增加与真非负行的距离。于是好行均在某一非负网点 \(2\alpha\) 以内。

对这些网点逐项开方，作为行函数的近似子空间。因 \(A\) 逐点非负，真行除以 \(\sqrt{\pi(x)}\) 后与选中网点平方根的二范数平方差至多 \(2\alpha\)。坏行取零。总 Hilbert–Schmidt 误差平方至多 \(2\alpha+\epsilon/\alpha\)。将每个好行投到该子空间，或按有序奇异值变分，超过该网点数的平方谱尾至多同一上端。所以
\[
                Q_r\le 2\alpha+\epsilon/\alpha+(5/\alpha)^r s^2 .
\]
取 \(\alpha=\epsilon^{1/[4(r+1)^2]}\)，用 (R5) 并令 \(\epsilon\downarrow e_r(p)\)，得 (R3)。例如可取
\(C_r=3+5^r(\binom{(r+1)^2}{r+1}/(r+1)!)^{1/[2(r+1)]}\)，
\(C'_r=C_r((r+1)!)^{1/[4r(r+1)^2]}\)。

## 3　和后验平方根的区别

在某个固定的非主子表上，矩阵与逐项平方矩阵的行列式可以一项为零而另一项非零。这里没有逐表支配。聚合输入 (R1) 很小时，由行列式枢轴先得到整张联合律的低秩逼近。只有回到完整对径核的非负谱，(R5) 才有理由成立。最后的行网格另行控制了频谱尾。仅得 \(\lambda_{r+1}\to0\) 本身不够。对于一般粗边缘只能先用 (R1)–(R2) 和随机通道的收缩，再回传到**原对径片**使用 (R3)，见 [COARSE](COARSE.md)。
