# 从对径两带恢复小盒全部定比热时

这里给 [SHORT](SHORT.md) 的有限形状补充。固定原群、表示和真实指定极限。沿用 [SHAPE (A2)](SHAPE.md) 的 \(L(X),F(r)\)。对每个 \(r>0\)，当 \(X\downarrow0\) 时有
\[
 \boxed{\quad
 S(rX;X^3)=L(X)-\tfrac{3D}2\log r+D F(r)+o(1).
 \quad}                                                            \tag{A10}
\]
余项对 \(r\) 在正实紧集上一致，且任意固定阶 \(r\) 导数也一致趋零。主项有三种来源，分别为四个谐分量、连续动能和非零空间频率。下文先取半整数 \(r\)，用有限格正转移的算子比较恢复真空归一。最后用 Laplace 确定性得到一般 \(r\)。

## 1　两带平方根的矩

固定一个 \(8\mid R_p\) 的原周期，写 \(R=R_p,\ d=R/2,\ h=a_p+c\log(R/X)\)。应用 [DIAGONAL](DIAGONAL.md) 的 \(k=2\)。其整除条件及 [WIRING](WIRING.md) 实际只需每层 \(n_i/k\) 为 4 的倍数、\(T_i=L_{i-1}T_{i-1}\)，由 \(8\mid R\) 已满足。取任一充分大的固定 \(A\)，满足 DIAGONAL §3 的条件并覆盖下文全部读锥。一直取每个固定 \(h\) 后充分大的 \(N\)，且 \(N\ge j(h)\)。

本页写 \(Z(u)=e^{S_N(u)}\) 表示**原格真空归一**热迹，\(Z_r\) 则为 SHAPE 的辅助格积分。记 \(M=\exp[L(X)+D F(1)]\)。在原方格的 \(m\) 层上取 [REVERSAL](REVERSAL.md) 两条对径带，联合密度为 \(p(y,z)\)，关于带边的乘积概率 Haar。定义两个实对称 Hilbert–Schmidt 积分核
\[
                H(y,z)=\sqrt{p(y,z)},\qquad
                H_0(y,z)=\sqrt{P_2(y,z)}.
\]
平方根逐点取。两核的 Hilbert–Schmidt 范数均为一。由 (A1)，前者的受限子密度与后者的平方相对误差一致 \(o(1)\)。域外概率 \(\le e^{-c n^{10}/y_0}\)，这里 \(y_0=2+\log b_m\)。故
\[
 \|H-H_0\|_2=o(1),\qquad
 \|H\|_{\rm op}\le(1+o(1))\|H_0\|_{\rm op}
                                      +e^{-c' n^{10}/y_0}.        \tag{M1}
\]
后式用非负核点态支配及坏子密度平方根的 Hilbert–Schmidt 范数。

按 [DIAGONAL §2](DIAGONAL.md) 的局部截断，把一个间隔 \(n/2\) 的段隙积分记为 \(U(y,z)\)，只读两条相邻冻结带。纯带内因子分给下一段，或对两段各取一半。对任意整数 \(j\ge2\)，在 \(r=j/2\) 的同一辅助格上有
\[
    Z_{j/2}P_j(y_0,\ldots,y_{j-1})
                     =\prod_{i\bmod j} U(y_i,y_{i+1}) .
\]
此处 \(y_i\) 是带构型。局部因子读取距离小于带宽的四分之一，故 \(U\) 的公式对每个 \(j\) 相同。于是
\[
 \operatorname{Tr}H_0^j
        =\frac{Z_{j/2}}{Z_1^{j/2}}
                      \int\sqrt{P_j P_j^\leftarrow}.                \tag{M2}
\]
没有假设 \(U\) 为正定核或对称核。对每个固定 \(j\)，积分由 [REVERSAL (A6)](REVERSAL.md) 趋于一。对任意 \(j\) 该积分至多一。

取 \(j=2r_h\) 偶数，其中 \(r_h=\lceil(\log h)^2\rceil\)。由 (A3)、(A4)、(M2)，
\[
 \|H_0\|_{\rm op}
    \le (\operatorname{Tr}H_0^{2r_h})^{1/(2r_h)}
    \le Z_{r_h}^{1/(2r_h)} Z_1^{-1/2}
    \le (1+o(1))M^{-1/2}.
\]
所以同样上端适用于 \(H\)。对固定 \(j\ge2\)，由望远镜展开、(M1) 和 Schatten Hölder，
\[
 \left|\operatorname{Tr}H^j-\operatorname{Tr}H_0^j\right|
                                    =o(M^{1-j/2}).                 \tag{M3}
\]
取差核与另一核各一个 Hilbert–Schmidt 范数，其余 \(j-2\) 项取算子范数即可。

## 2　原格迹的共同尺度

两条带在原 Wilson 圆上用长 \(a\) 的路径段独立读取，起点相距 \(d\)。\(a\) 如 DIAGONAL §2，必要时把 \(a\) 加一原格距使 \(d-a\) 为偶数格步。与 [SMALL (V4)](SMALL.md) 同样由 (J5) 和 \(a\) 的上界，路径联合密度平方根的算子范数至少为
\((1-o(1))Z(R)^{-1/2}\)。将两段独立通过观测核，此范数只能上升。确切地说，令 \(q(w,v)\) 为路径密度，\(b(y|w)\) 为带观测密度，以 \(\mu\) 为稳态段律。对任意两个实试函数 \(f,g\)，插入 \(b(y|w)b(z|v)\) 再逐 \(y,z\) 用 Cauchy，得到
\[
 \left|\int\sqrt{q(w,v)}f(w)g(v)d\mu(w)d\mu(v)\right|
 \le \int H(y,z)
       \left(\int b(y|w) f(w)^2 d\mu(w)\right)^{1/2}
       \left(\int b(z|v) g(v)^2 d\mu(v)\right)^{1/2}dy\,dz .
\]
两新试函数有相同 \(L^2\) 范数。由第 1 节，
\[
                           Z(R)\ge(1-o(1))M.                       \tag{M4}
\]
另一方面 [DIAGONAL (J1)](DIAGONAL.md) 和 (A1)、(A3) 给
\[
        Z(d)/\sqrt{Z(R)}
          =(1+o(1)) Z_{1/2}/\sqrt{Z_1}\asymp\sqrt M .
                                                                    \tag{M5}
\]
因为 \(Z(d)\ge Z(R)\)，两式给 \(Z(R)\asymp Z(d)\asymp M\)。这里只需 (J5) 的粗压强输入，未引用 (U7)。

## 3　对角迹的饱和给近秩一

沿 [DIAGONAL §1](DIAGONAL.md) 的稳态表示，\(Q=Q_{d-a}\)，
\[
        C_{i,y}= M_y^{1/2} T_i Q^{1/2},\qquad
        A_y=C_{0,y}^\dagger C_{1,y},\qquad
        B_y=C_{0,y}^\dagger C_{0,y}.
\]
\(M_y\) 是乘 \(b(y|w)\) 的算子。这里的 \(A_y\) 已含两侧各半段空弧。于是
\[
 \begin{split}
    p(y,z) Z(R)&=\operatorname{Tr}(A_y A_z),\\
    \int C_{i,y}^\dagger C_{i,y}\,dy&=Q,\qquad
    \int A_y\,dy=Q_d,\\
    \int (C_{1,y}-C_{0,y})^\dagger(C_{1,y}-C_{0,y})\,dy
                         &=2(Q-Q_d).
 \end{split}                                                        \tag{M6}
\]
由时间凸性和 (J5)，\(Z(d-a)=(1+o(1))Z(d)\)，长度 \(2d-2a,2d-a,2d\) 的迹也彼此相差 \(1+o(1)\) 倍。取 Hilbert–Schmidt Cauchy，
\[
      \int\|A_y-B_y\|_1\,dy
           \le [2 Z(d-a)(Z(d-a)-Z(d))]^{1/2}=o(M).
\]
由 (J2)、(J3) 和 (J1) 的双侧比较，
\[
        \int [\operatorname{Tr}A_y^2]^{1/2}\,dy
                                  =(1+o(1))Z(d-a).
\]
因 \([\operatorname{Tr}A_y^2]^{1/2}\le\|A_y\|_2\)，且
\(\int\operatorname{Tr}B_y\,dy=Z(d-a)\)，故
\[
                 \int(\operatorname{Tr}B_y-\|B_y\|_2)\,dy=o(M).
\]
\(B_y\) 是非负自伴，且保持非负函数，因 \(Q^{1/2}\) 为整步正核。取其最大特征值及一个非负单位特征向量，所得秩一部分写为 \(D_y=|v_y\rangle\langle v_y|\)，范数吸收特征值平方根，零算子时取零。可测选择可用 \(B_y\) 的幂作用在常数一上再归一化取极限。最大特征空间包含非负向量，因取绝对值不减 Rayleigh 商，故非零时投影不为零。由
\(\|B_y\|_2^2\le \|B_y\|_{\rm op}\operatorname{Tr}B_y\)，有
\[
    0\le D_y\le B_y,\qquad
      \int\operatorname{Tr}(B_y-D_y)\,dy=o(M).
\]
这里不需要每个 \(y\) 都接近秩一。写 \(D_*=\int D_y\,dy\)，则 \(0\le D_*\le Q\)，\(\|Q-D_*\|_1=o(M)\)。

下面在两带密度上比较。这一步不能直接将上一行的两个迹范数相乘。把 (M6) 中 \(\operatorname{Tr} A_y A_z\) 逐一改为 \(\operatorname{Tr} B_y B_z\)，每一项的绝对差积分至多
\[
     \big[2\operatorname{Tr}((Q-Q_d)Q)\big]^{1/2}
                        \big[\operatorname{Tr}(Q^2)\big]^{1/2}
                        =o(M).
\]
例如第一项取
\(\|(C_{1,y}-C_{0,y})C_{0,z}^\dagger\|_2\)
和 \(\|C_{1,z}C_{0,y}^\dagger\|_2\)，对 \(y,z\) 用 Cauchy，再用 (M6)。第二项同理。由非负算子的迹配对，
\(\operatorname{Tr} B_y B_z\ge\operatorname{Tr} D_y D_z\)，差的积分为
\(\operatorname{Tr}(Q^2-D_*^2)\le2\|Q-D_*\|_1=o(M)\)。
故
\[
           G(y,z)=\langle v_y,v_z\rangle/\sqrt{Z(R)}
\]
与 \(H\) 的 Hilbert–Schmidt 距离为 \(o(1)\)，因为 \(G\ge0\) 逐点，且两者平方的 \(L^1\) 差为 \(o(M)/Z(R)\)。

## 4　恢复半整数热时并固定归一

\(G\) 的非零谱就是 \(D_*/\sqrt{Z(R)}\) 的非零谱。故
\(\|G\|_{\rm op}\le1/\sqrt{Z(R)}=O(M^{-1/2})\)。
如 (M3) 得
\(\operatorname{Tr}G^j-\operatorname{Tr}H^j=o(M^{1-j/2})\)。
又 \(D_*,Q\) 的算子范数均至多一，故
\[
     \left|\operatorname{Tr}D_*^j-Z(j(d-a))\right|
                        \le j\|D_*-Q\|_1=o(M)
\]
对每个固定整数 \(j\ge2\) 成立。由凸性和阶序，
\(0\le S_N(j(d-a))-S_N(jd)\le(2a/d)S_N(jd/2)=o(1)\)，
且 \(Z(jd)\le Z(R)\)。代回 (M2)、(M3) 和 (A6)，
\[
            \frac{Z(jd)}{Z(R)^{j/2}}
               =\frac{Z_{j/2}}{Z_1^{j/2}}+o(M^{1-j/2}).              \tag{M7}
\]
右侧第一项本身为 \(\asymp_j M^{1-j/2}\)。对 \(j=1\) 的同式已由 (M5) 给出。

令 \(\lambda=Z(R)/M\)。由 (M4)、(M5)，\(1-o(1)\le\lambda\le C\)。若取任一有限聚点 \(\lambda_*\)，用 (A3)、(M7) 及 \(Z(jd)\le Z(R)\)，对所有固定半整数 \(r=j/2\ge1\)，
\[
       \lambda_*^r r^{-3D/2}
                         \exp[D(F(r)-F(1))]\le\lambda_* .
\]
\(F(r)\to0\)，所以 \(\lambda_*\le1\)。故 \(\lambda\to1\)。此处是先对每个固定 \(j\) 取小盒极限，再令 \(j\to\infty\)，没有把 (A6) 用于无界的带数。对每个 \(X\) 先取 \(N\to\infty\)，(R1) 及 (M7) 即得 (A10) 在全部正半整数上的形式。

## 5　正实热时

对原极限的热表取
\[
        f_X(z)=e^{-L(X)}\sum_\nu e^{-z X E_\nu(X^3)}
                                      \qquad(\Re z>0).
\]
已证 \(S_\square(X)=L(X)+O(1)\)，以及
\(S(X/2;X^3)-S_\square(X)=O(1)\)。由时间凸性 \(H_\square-S_\square=O(1)\)。所以从 [UV §3–4](UV.md) 的 (U9) 起，原样推出 (U6)、(U7)。这一路无需 UV §2 的带互信息上端或轨道管下端。于是 \(f_X\) 在右半平面的紧集上一致有界，由 \(|f_X(z)|\le f_X(\Re z)\) 得到。

定义有限正测度
\[
   \mu_X=e^{-L(X)}\sum_\nu
           e^{-X E_\nu(X^3)}
                  \delta_{\exp[-X E_\nu(X^3)/2]}
                         \quad\text{于 }[0,1].
\]
其所有非负整数矩由 (A10) 的半整数值收敛。多项式一致逼近给 \(f_X(z)\) 对全部实 \(z\ge1\) 的极限。具体候选
\(f(z)=z^{-3D/2}\exp[D F(z)]\)
确为正谱 Laplace 变换。第一因子由 Gamma 积分，第二因子为
\(\prod_{k\ne0}(1-e^{-2\pi z|k|})^{-2D}\)，逐项非负展开即得。故同样半整数矩确定的极限在 \(z\ge1\) 即为此候选。由局部有界的解析族紧性及恒等定理，\(f_X\to f\) 在整个右半平面局部一致。正实紧集上 \(f\) 有正下端，故取实对数后各阶导亦收敛。得 (A10)。

