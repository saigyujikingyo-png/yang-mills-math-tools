# 只剩负侧时，二阶质量还要向更窄的窗集中

保留[主稿](README.md)的同一相容实表，另设
\[
          X_nJ_n=O(1),\qquad b_n\to0,\qquad\text{无严格初值}.
\]
固定 \(S=(x,y,z)\)，不失一般性取 \(x=\max\{x,y,z\}\ge1,\ y,z\ge1\)，令 \(V_S=xyz\)。取任一 \(B_n\to0\) 满足 \(V_S B_n\ge\sup_{j\ge n} a_j(S)\)。可取 \(B_n=V_S^{-1}\sup_{j\ge n} a_j(S)\)，也可取 \(B_n=\sup_{j\ge n} b_j\)。由 (N10)，后尾 \(a_n(S)>0\)。特别地，可取任意无界的满足 \(a_n(S)=\sup_{j\ge n}a_j(S)\) 的层号列。这种列总存在，因为任一晚层起的正上确界都能在有限位置达到。本页只按已形成实表的层号取限，\(B_n\) 不用作改变裸参数的输入。

沿取到带平移聚点 \(G\) 的任一子列，若
\[
                   \sum_{\lambda_i(S)>0}\lambda_i(S)^2\to0 ,
\]
则
\[
 \boxed{\qquad
 \lim_{\epsilon\downarrow0}\liminf_n\frac12
    \sum_{|\lambda_{ni}(S)|\le\epsilon B_n}\lambda_{ni}(S)^2
                 \ \ge\ \frac{y^2z^2}{4} C_G(2x)>0 .
 \qquad}                                                          \tag{N28}
\]
这把 (N7) 的先放大窗换成先取层极限、再将窗宽比例送零。注意窗的单位变成了 \(B_n\)。在 \(B_n=O(a_n(S))\) 的子列上同样可用 \(a_n(S)\)。零点的正侧、负侧是按共同四体积减法后的原指数 \(\lambda=a-w\) 计。

两个直接的必要下端是
\[
\sum_{\lambda_i(S)>0}\lambda_i(S)^2\to0
      \quad\Longrightarrow\quad X_S B_n D\to\infty.               \tag{N29}
\]
\[
 2\le T_n\le\sqrt{X_S},\quad T_n B_n\to\infty
      \quad\Longrightarrow\quad B_n^2[X_S-X_S(T_n)]\to\infty .    \tag{N30}
\]
这里 \(X_S=X_S(1)\)，\(D\) 见主稿 (N1)。因此在 \(B_n=O(a_n(S))\) 的任一列上，若 \(T_n\to\infty,\ T_n\le\sqrt{X_S}\)，就有
\[
 \boxed{\qquad
  \frac{\log^2(2T_n)}{T_n^2}\,[X_S-X_S(T_n)]\longrightarrow\infty.
 \qquad}                                                          \tag{N31}
\]
这排除了[单形状对照](TIME.md)的临界对数阶在这些层上持续出现。没有证明任意层都满足 \(B_n=O(a_n(S))\)。

## 1　先固定两根旁观边，再让时间随层增长

取整数 \(q\) 足够大，\(Y=qy,\ Z=qz,\ W=YZ,\ Y,Z\ge x\)，用 \(t>x\) 作另一根边。对固定 \(s>0\)，取时间 \(T=s/(W B_n)\)，置
\[
       F_{n,q}(s,t)=B_n^2[Z_n(T;t,Y,Z)-h_n].
\]
在空间 \((t,Y,Z)\) 写 \(v_i=-\lambda_i/(WB_n)\)。因 \(a_n(t,Y,Z)\le t W B_n\)，有 \(v_i\ge-t\)。在 \([-t,+\infty]\) 提取有限正测度
\[
 \nu_{q,t}=\lim_n\frac1{W^2}\sum_i
                  \lambda_i^2 e^{\lambda_i}\delta_{v_i}.
\]
先对所有有理 \(t>x\) 和所需整数 \(q\) 作共同提取。由 (N4) 及 \(f(-\infty)=0\)，
\[
      F_q(s,t)=\lim_n F_{n,q}(s,t)
         =s^2\int_{v<\infty} f(-sv)\,d\nu_{q,t}(v).
                                                                    \tag{N32}
\]
确实 \((T-1)\lambda_i=-(s-WB_n)v_i\)，右侧核在紧化上对固定 \(s>0\) 一致收敛。有限 \(v\) 的质量至多 \(2A_G(t,Y,Z)/W^2\)，由先取固定的原指数窄窗、再缩窗得到。以下将 \(\nu_{q,t}\) 在 \(+\infty\) 的部分丢掉，对有限部分再次在 \([-t,+\infty]\) 作 \(q\to\infty\) 弱提取，记有限部分的极限为 \(\nu_t\)。再次丢掉 \(+\infty\) 的质量。由 (W20)，\(\nu_t\) 总质量至多 \(2C_G(t)\)。

核对 \(t\) 上的正性和连续性。对每个固定实 \(s>0\)，\(F_{n,q}(s,t)\) 关于 \(t\) 凸。极限在有理点有限，故在实紧段一致收敛，再依同一理由作 \(q\) 极限，记为 \(F(s,t)\)。这也给出 (N32) 的二次极限 \(F=s^2\int f(-sv)d\nu_t\) 在有理 \(t\) 上的表达。用 \(t\) 作热时间，空间首指数由[逐轴压强 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 给出
\[
       a_n(T,Y,Z)\le s x^2\,(T^{-2}+Y^{-2}+Z^{-2})                \tag{N33}
\]
于 \(T\ge x\)。即依次放开三根边，每步在长度 \(x\) 处用 \(\mathcal P_n(\infty,x,x,x)\le a_n(S)/V_S\le B_n\)。同样，对于固定 \(t\ge x\)，
\[
 \frac{a_n(t,Y,Z)}{W B_n}
       \le \frac{t\,\mathcal P_n(\infty,\infty,\infty,t)}{B_n}
                    +t x^2(Y^{-2}+Z^{-2})
       \le 16x^4t^{-3}+t x^2(Y^{-2}+Z^{-2}) .                     \tag{N34}
\]
末步取 \(2^j x\le t<2^{j+1}x\)，用 \(\mathcal P_{n+j}(\infty,x,x,x)\le B_n\) 和压强单调。这一步用到了未来的上端。

由 (N34)，\(\nu_t\) 支撑在 \(v\ge-16x^4 t^{-3}\)。于是
\[
             0\le F(s,t)\le s^2 C_G(t)e^{16s x^4/t^3}.
\]
先在有理 \(t\) 成立，再由连续性恢复。固定 \(s\) 时此量在 \(t\to\infty\) 趋零。由 (N33)，\(t\mapsto F(s,t)\) 是**完全单调**函数，并有全纯延拓
\[
           |F(s,\zeta)|\le F(s,\Re\zeta)\quad(\Re\zeta>x).          \tag{N35}
\]
详细地，对该固定 \(s\)，由两次实紧段收敛选择一条对角列使 (N33) 右端趋零。\(F_{n,q}\) 的时间二阶导数是正指数和，由中心差给各紧段上端，复模受实部处的值控制。一次割线及两次积分给出二阶导数的局部收敛。二阶正测度在每个 \(t_1>x\) 乘热权后有界，能量下端为 \(-o(1)\)，故弱提取并在 \(t>t_1\) 去掉远尾，得到 \(F_{tt}(s,t)=\int_{[0,\infty)}e^{-tE}d\sigma_s(E)\)。各 \(t_1\downarrow x\) 的表示按 Laplace 唯一性相容。非负凸函数 \(F\) 趋零，一阶导数也趋零。由无穷端积分两次得 \(F(s,t)=\int_{E>0} E^{-2}e^{-tE}d\sigma_s(E)\)，同时排除 \(\sigma_s\) 的零点质量。这给出 (N35)，没有假定首指数归零后的长时间迹在换轴时不变。

## 2　证实没有丢失任何二阶原子

以下在 \(t\ge2x\) 证明
\[
      \boxed{\quad\nu_t(\mathbb R)=2C_G(t),\qquad
                 \operatorname{supp}\nu_t\subset[-16x^4 t^{-3},2048x^4 t^{-3}].\quad}
                                                                    \tag{N36}
\]
先取有理 \(t\)。正的 \(v\) 对应负的原指数。用 (N20) 之前的横轴比较，取 \(\tau=t/2,\ t'=2t,\ r=3\)，得 \(v\le3v'+C_n/(WB_n)\)。由 (N34) 和 \(U_n/(WB_n)\le x^2(Y^{-2}+Z^{-2})\)，
\[
            \limsup_{q\to\infty}\limsup_n \frac{C_n}{WB_n}
                      \le 256x^4 t^{-3}.
\]
因此对充分大的固定 \(q\) 和随后充分晚的 \(n\)，若 \(v>2048x^4t^{-3}\)，则 \(v'>v/4>2048x^4(2t)^{-3}\)。迭代固定 \(k\) 次，只需 \(q\) 先对这 \(k\) 步足够大。对初始 \(|\lambda|\le\epsilon\) 的这部分编号，(R2) 反向上端给末窗 \(|\lambda^{(k)}|\le4^k\epsilon\)，因为每步的修正在固定 \(q\) 时趋零。于是
\[
 \limsup_{q\to\infty}\lim_{\epsilon\downarrow0}\limsup_n
   \frac1{W^2}\sum_{\substack{|\lambda_i|\le\epsilon\\v_i>2048x^4t^{-3}}}
             \lambda_i^2
      \le 16^k\, 2C_G(2^k t) .
\]
末端可用任意相邻更大的连续窗，再缩窗。右端为 \(O_t(4^{-k})\)，故为零。负 \(v\) 的另一端由 (N34) 直接处理。对任意连续紧支撑截断，在 (N36) 区间的邻域内等于一且在 \([0,1]\) 中取值，固定 \(q\) 先取 \(n\) 极限，截断内只有趋零的原指数。与完整窄窗的二阶质量之差由上述两端控制。再取 \(q\) 极限即得总质量，任意外部紧支撑测试也由同一估计消失。这证明 (N36)，包括原先可能在第二次紧化中逃走的部分。

所有实 \(t\ge2x\) 可由有理 \(t\) 趋近后弱提取。支撑在局部共同紧集，\(C_G\) 和 \(F(s,\cdot)\) 连续，所得表示同时对全部 \(s>0\) 成立。也可由 \(f\) 在零点的每阶 Taylor 系数均非零认出唯一测度。这里先完成固定 \(q\) 和固定 \(k\) 所需的层提取，未对任意 \(q_n\to\infty\) 声称 (N36)。

## 3　由一个空间的正侧消失逼出单侧支撑

按本页假设，沿原反设列有 \(\sum_{\lambda_i(S)>0}\lambda_i(S)^2\to0\)。对起点 \(S\) 也用 \(v=-\lambda/B_n\) 在 \([-xyz,+\infty]\) 提取
\(\rho=\lim_n\sum_i\lambda_i^2 e^{\lambda_i}\delta_{v_i}\)。
其有限部分支撑在非负半轴。按 (N3)，从 \(S\) 到 \((2x,qy,qz)\) 的时间倍率 \(2q^2\)。令 \(\alpha=2/(yz)\)，则 \(2q^2 T=\alpha s/B_n\)，故
\[
    0\le \frac{F(s,2x)}{s^2}\le
          \alpha^2\int_{v<\infty} f(-\alpha s v)\,d\rho(v)
                       \le \tfrac12\alpha^2\rho([0,\infty)).
                                                                    \tag{N37}
\]
这里按 (N4) 先固定 \(q,s\) 送 \(n\to\infty\)，再送 \(q\to\infty\)。(N3) 对移动的 \(T\) 可用，因每个固定 \(q\) 的终端空间有独立于层的非零标记下端。

由 (N35)，\(H(s,\zeta)=F(s,\zeta)/s^2\) 在 \(\Re\zeta>2x\) 对实 \(s>0\) 一致有界。实 \(t>2x\) 上，(N36) 和 (N32) 给
\[
        H(s,t)=\int_0^1\int (1-u)e^{-s u v}\,d\nu_t(v)\,du .
\]
这是紧支撑正测度的 Laplace 变换。因它在 \(s>0\) 有界，不能有 \(uv<0\) 的质量。其支撑故在 \([0,2048 x^4 t^{-3}]\)。[解析引理 (N23)–(N27)](SECTOR.md) 迫使全部质量位于零点，于是 \(H(s,t)=C_G(t)\)。由连续性回到 \(t=2x\)，再在 (N37) 送 \(s\to\infty\)，有
\[
                      C_G(2x)\le \alpha^2\rho(\{0\})/2 .
\]
对每个固定 \(\epsilon>0\)，在达到原窗质量下极限的子列作上面的全部提取。弱收敛在开窗 \((-\epsilon,\epsilon)\) 给下端，权 \(e^{\lambda_i}\) 在窗内趋一。故得 (N28)。这一步只约束正侧消失的子列，没有证明这种消失一定发生。

## 4　回到只含热概率或普通热迹的量

由 (N11)，\(H_0=X_S\asymp X_n\to\infty\)，\(H_0 B_n^2\gtrsim1\)。在 (N28) 的窗内 \(d_i=\lambda_i+O(\lambda_i^2+1/H_0)\)，平方误差和为 \(o(1)\)。原窗对任意固定小 \(\epsilon\) 都含在 \(|d_i|\le 2\epsilon B_n\) 内，且 \(H_0 p_i\to1\) 一致。因此若正侧消失，对每个固定 \(\epsilon>0\) 有
\[
        \liminf H_0\mathbb E_p[d^2\mathbf1_{|d|\le\epsilon B_n}]
                                                     \ge c_S>0 .   \tag{N38}
\]
由 (W17) 此下端可独立于 \(G,\epsilon\)，也可对任一反例列先提取。左端逐层至多为 \(\epsilon B_n H_0 D\)，即得 (N29)。

为证 (N30)，反设 \(B_n^2 R(T_n)\) 有界，省去下标。由 \(T B_n\to\infty,\ T\le\sqrt{H_0}\)，故 \(R(T)/H_0\to0\)。设 \(V=(1+d)^{T-1}\)。由 (N11)，取固定大 \(K\)，至少一半热概率满足 \(d\le K/\sqrt{H_0}\)，故其上 \(V\le e^K\)。由 (N17) 及 (N18) 证明的同一均值分拆，必有 \(\mathbb E_p V\le2e^K\)，继而 \(\operatorname{Var}_p V=O(R(T)/H_0)=O(1/(H_0 B_n^2))\)。于是
\[
        (T-1)\mathbb E_p (d_+)^2
              \le\operatorname{Cov}_p(d,V)
                       =O(1/(H_0 B_n)).
\]
第一处用 Bernoulli 不等式及负侧非负的乘积，第二处用 Cauchy 及 (N11)。故 \(H_0\mathbb E_p(d_+)^2\to0\)。在 \(\lambda_i>0\) 上有 \(0<\lambda_i\le xyz\, b_n\)，\(H_0p_i\to1\) 一致，且至多 \(O(H_0)\) 根。借同一平方误差界得 \(\sum_{\lambda_i>0}\lambda_i^2\to0\)。应用 (N38) 和 (N17) 后的标量下界，
\[
        \operatorname{Cov}_p(d,V)
        \ge\frac{T-1}{1+(T-1)\epsilon B_n}
              \mathbb E_p[d^2\mathbf1_{|d|\le\epsilon B_n}] .
\]
乘以 \(H_0 B_n\) 的下极限至少为 \(c_S/\epsilon\)，与不依赖 \(\epsilon\) 的上端矛盾。得 (N30)。

最后若 (N31) 失败，取 \(R(T)=O(T^2/\log^2(2T))\) 的反例列。由 (N16)，\(T a_n(S)\to\infty\)，从而 \(T B_n\to\infty\)。另一方面 \(R(T)=o(H_0)\)，(N18) 给 \(T a_n(S)=O(\log T)\)。此时 \(B_n=O(a_n(S))\) 给 \(B_n^2 R(T)=O(1)\) 与 (N30) 矛盾。这个上端对每个空间可用该空间自己的未来上确界来核对。
