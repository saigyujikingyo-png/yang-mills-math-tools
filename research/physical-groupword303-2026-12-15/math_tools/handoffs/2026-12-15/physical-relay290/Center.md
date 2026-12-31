# 两端片只读局部环，或各自只读一只小盒

沿 [首页](Visits.md)。以下全部本身都是未筛选两圆的有限格不等式，既不把空号当正端权，也不先混合不同空间的热谱。令 \(t=4a,\ A=W_t,\ B=W_{T-t}\)。此处要求 \(T>t\)。记 \(\mathbb P,\mathbb Q\) 分别为同一空间普通 \(T,2t\) 圆在 \(0,t\) 的两张时间片上的边缘。相对于端片积 Haar，
\[
 p=AB/F(T),\qquad q=A^2/F(2t),\qquad
 D=\log(p/q),\qquad R=[D]_0^L.                                    \tag{CT15}
\]
这里 \(AB,A^2\) 是逐点乘积。同一校准和原整步保证两式有共同的那段 \(A\)。不能用一份任意的参考热图代替 \(q\)。

## 1　相对中心的八种读数

沿 [SR25 前的完整片论证](Loops.md) 及其 [#120 P45–47](../physical-wall120/README.md) 输入。基本表示 \(SU(2)\) 一张完整三维原片的四步六步环在 Haar 满测处给出点规及三个平坦中心号模掉后的轨道。逐点规可在两端独立用，三轴中心在整条时间上同步作用是两只真律的共同对称。故两张片只读这些环，忘掉的相对作用由把第二张片独立翻中心的群 \(G\) 给出，\(M=|G|=8\)。以下证明也适用于任一有限保测对称群和相应轨道。令
\[
 A_g=A(u,gv),\quad B_g=B(u,gv),\quad
 D^\circ=\log\frac{F(2t)\sum_g A_g B_g}{F(T)\sum_g A_g^2},\quad
 R^\circ=[D^\circ]_0^L .
\]
\(D^\circ\) 是两份环像的实际似然比对数，由 Haar 底上群平均，未把实得后验擅置为均匀。令 \(C=D-D^\circ\)。正性给出
\[
 e^{C/2}
 =\sqrt{\frac{B\sum_g A_g^2}{A\sum_g A_g B_g}}
 \le\frac{\sqrt{\sum_g A_g^2}}A
 \le\frac{\sum_g A_g}A .
\]
右端至少一。若 \(\tau_g\) 为相应酉算子，则
\[
 E_{\mathbb P}\frac{A_g}{A}
   =\frac{\int A_g B}{F(T)}
   =\frac{\operatorname{Tr}(\tau_g W_T)}{F(T)}\le1               \tag{CT16}
\]
（换成逆元仅换命名）。等号来自同一补弧的真半群和迹循环，末步由正半定热算子与酉范数。另 \(E_{\mathbb P}e^{-C}=1\)，这是沿每一条保留记录的纤维交换两份条件律。因此
\[
 \begin{split}
 \mathbb P(D-D^\circ>u)&\le M e^{-u/2},&
 \mathbb P(D^\circ-D>u)&\le e^{-u},\qquad u\ge0,\\
 E_{\mathbb P}(R-R^\circ)_+&\le2\log M,&
 E_{\mathbb P}(R^\circ-R)_+&\le1. 
 \end{split}                                                      \tag{CT17}
\]
对第一项用 Jensen 及右端至少一。固定一个中心符号下的两份条件概率仍可相差指数倍。这里之所以能删，是 \(A\) 同时出现在 \(p\) 和 \(q\) 内，且 \(q\) 的另一段也恰好是它。不同于任意一位变量的一般性声称。

于是 [SR1–3、SR19–20、SR27–28](Clockwork.md) 中 \(R\) 均可换成 \(R^\circ\)。在任一质量有正下端的筛选支，绝对均值代价至多 \((2\log8+1)\) 除筛选质量。对整圈多项式个预定位置同时替换，最大值为 \(O_{\Pr}(\log L)\)。若在空号支 \(R/L\to1\)，局部环事件 \(R^\circ>(1-\epsilon)L\) 在长圆上仍有质量 \(1/2+o(1)\)，在短圆上至多 \(X^{-1+\epsilon}\)，后者从环像的真似然直接得出。

## 2　任意两份单片局部读数

可把两张片各自压到一只盒，允许不同的预定位置、不同的分箱或随机信道。两份信道仅用各自片和独立私币，两只圆用相同规则。写 \(U,V\) 为两个读数，\(\bar p,\bar q\) 为两份联合密度，相对各自 Haar 推前底的积。记
\[
 D_{\rm box}=\log(\bar p/\bar q),\quad R_{\rm box}=[D_{\rm box}]_0^L,
 \qquad r_{\rm box}=\|\sqrt{\bar q}\|_{\rm op}^{-2}.
\]
逐点开方后的核从第二读数的二范空间到第一读数的二范空间。分箱时直接用概率质量表的平方根。\(1\le r_{\rm box}\le F(2t)e^{-2ct}\)。上端见下文。盒可以很小，不要求 \(r_{\rm box}\) 有任何事前下端。令 \(w(U,V)\ge0\) 有界，真律满足
\[
 \boxed{\quad
 E_{\mathbb P}\big[w e^{(D-D_{\rm box})/2}\big]
 \le \frac{F(T-t)}{F(T)}\,\sqrt{F(2t)}
                  \,\|w\sqrt{\bar q}\|_{\rm op} .\quad}             \tag{CT18}
\]

**证明。** 先按乘积 Haar 底给 \(U,V\) 条件化，记条件期望为 \(\mathcal E\)。有 \(\bar p=\mathcal E(AB)/F(T)\)，\(\bar q=\mathcal E(A^2)/F(2t)\)。逐条件用 Cauchy，
\[
 \mathcal E(\sqrt{A} B^{3/2})
 \le\sqrt{\mathcal E(AB)}\,\sqrt{\mathcal E(B^2)} .
\]
故左边至多为
\[
 \frac{\sqrt{F(2t)}}{F(T)}
           \int w\sqrt{\bar q}\,\sqrt{\mathcal E(B^2)}.
\]
令 \(B=\sum_j b_j\,\xi_j\otimes\xi_j\) 为真实补弧正半定谱分解。两个底测度给各自读数后仍独立，故由条件二范三角不等式
\[
 \sqrt{\mathcal E(B^2)}
 \le\sum_j b_j
   \sqrt{E_{\rm Haar}(\xi_j^2\mid U)}
   \sqrt{E_{\rm Haar}(\xi_j^2\mid V)} .
\]
各个根号函数在相应推前底的二范恰为一，\(\sum b_j=F(T-t)\)。先取有限谱和，余项的条件二范在外层二范中以 HS 范数控制。这就证明 CT18。为核对 \(r_{\rm box}\) 上端，取 \(A\) 的非负单位首向量 \(\xi\)，由同一条件 Cauchy，
\[
 e^{ct}=\int A\,\xi\otimes\xi
 \le \sqrt{F(2t)}\,\|\sqrt{\bar q}\|_{\rm op}.
\]
这里没有把条件化后的补弧当作另一条正半群。

主峰列上 \(F(2t)=X+X^{o(1)},\ F(T-t)/F(T)\le C\)，后者由凸性和 \(1<T-t<T\)。取 \(w=1\)，\(\Delta=L-\log r_{\rm box}\)，得
\[
 \mathbb P\{D-D_{\rm box}>\Delta+u\}\le C e^{-u/2}.
\]
另向有 \(\mathbb P\{D_{\rm box}-D>u\}\le e^{-u}\)。因此若 \(\log r_{\rm box}=L-o(L)\)，只读两只盒即可保留 \(R\) 的首阶。用 [SR19–20](Readout.md) 的空号支 \(P\) 及 \(\mu_T(E)=1/2+o(1)\)，
\[
 \boxed{\quad 2 E_{\mu_T} R_{\rm box}+\mathcal H
                      \ge\log r_{\rm box}-o(L).\quad}              \tag{CT19}
\]
确实 \(E_P R=L-\mathcal H+o(L)\)，而 \(E_P(R-R_{\rm box})_+\le\Delta+O(1)\)，这里 \(\Delta_-=o(1)\)。先在空号支积分才只损失一份 \(\Delta\)。结合 [CT12](Bridge.md) 的占比，可把左边 \(\mathcal H\) 放大成 \(2e^x L\mu_T(A_I)\)。结合 [SR3](Clockwork.md) 在空号支的项，还可换成只看原场的版本
\[
 2E_{\mu_T}(R_{\rm box}+S)+
   \frac{144}{1-d/4}\sum_{j=2}^dM_0^j\, E_{\mu_T} S_j/L
 \ \ge\ \log r_{\rm box}-o(L).
\]
这里 \(M_0\) 是 SR3 的空间分割数，\(S,S_j\) 取原定义。免去两处轴向交叉墙时可用 [CT14](Bridge.md) 的 \(d=1\) 条带版。

**另一个无需奇异值的读数。** 取 \(w=e^{i_{\mathbb Q}(U:V)/2}\)，由单调截断可用 CT18，因为 \(w\sqrt{\bar q}=\bar q/\sqrt{\bar q_U\bar q_V}\) 是条件期望的等距换底，算子范为一。得
\[
 \mathbb P\{D-D_{\rm box}+i_{\mathbb Q}(U:V)>L+u\}
                    \le C e^{-u/2}.
\]
这里 \(i_{\mathbb Q}\) 仍在长圆样本上读短圆真分母。没有将短圆互信息均值直接传给长圆。若一份分箱的 \(r_{\rm box}\) 小或 \(\mathbb Q\) 的信息仅在长圆很少访问的格上大，这两个结论允许相应退化。
