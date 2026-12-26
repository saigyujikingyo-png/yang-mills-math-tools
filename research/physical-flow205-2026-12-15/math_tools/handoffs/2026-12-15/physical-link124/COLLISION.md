# 三热迹复核与增长阶数中的逐根计数

接分析侧的峰窗补件与 [第 122 轮 U1–3](../physical-dwell122/THREE.md)。本篇只用同一张空间谱，所有时间均按实表，不把任意实幂解释成裸格一步。用 [第 117 轮 T1–6](../physical-heat117/TRANSITION.md) 的符号
\[
 p_i=e^{-w_i}/A,\quad X=(\sum p_i^2)^{-1},\quad L=\log X,\quad
 v_i=Xp_i,\quad c=\log\max v_i>0,\quad
 V=\sum v_i(v_i-1)^2 .
\]
把原 T1 中的 \(u_i\) 改写为 \(v_i\)，以便用
\[
 u_r(p)=r e_r(p)/e_{r-1}(p),\qquad
 F(t)=\sum_i v_i^t,\qquad q_i(t)=v_i^t/F(t).
\]
\(e_r\) 是初等对称和，支撑不足时取零延拓。假定 \(X\to\infty\)，
\(\log(2+V/c^2)=o(L)\)。令 \(F(t_*)=2X,\ t=t_*(1+z/L)\)，\(z\) 取有界实数。于是
\[
      t_* c/L\to1,\qquad F(t)/X=1+e^z+o(1).
\]
以下阶数与冷热两块均可随层变化。

## 1　分析侧三项检查

**条件 Gram。** 在 [LK1](README.md) 里令 \(R=D_{B,J}-D_J\)，其中 \(D_W\) 是从 \(A\) 预测到 \(W\) 再取伴随的 Gram 算子。记
\[
    g(a)=E\left[\operatorname{TV}(P_{B|A,J},P_{B|J})\mid A=a\right],
    \qquad d=E g=E d_J .
\]
投影差给 \(R\ge0\)。固定 \(J\) 时，按 \(B\) 的后验回抽 \(A'\)，再减独立抽 \(A'\)，有符号核按真 \(A\) 质量配重后对称。其每行总变差测度质量至多两倍上述 TV。混合 \(J|A\)，用 \(2|f(a)f(a')|\le |f(a)|^2+|f(a')|^2\)，得
\[
 R\le2M_g,\quad
 \Pr\{g>\epsilon\lambda/2\}\le 2d/(\epsilon\lambda),\quad
 \|1_{\{g\le\epsilon\lambda/2\}}\mathbf1_{[\lambda,\infty)}(R)\|_{\rm op}^2\le\epsilon .
                                                               \tag{LC1}
\]
末式将正谱投影以 \(R/\lambda\) 上控后两侧压缩。对 \(A\) 的任意标签，其预测概率向量从 \(q_J\) 到 \(q_{B,J}\) 的平方增益为 \(E\langle q_{B,J},q_{B,J}-q_J\rangle\)，至多 \(d\)。因概率向量逐项在零一间，此处不花标签数。故 LK8 把任意固定强度的全体预测向量集中到质量 \(X^{-1/14+o(1)}\) 的同一原事件。该事件依赖几何。没有拿它代替 P7 的斜片稀集。稀集上可有任意多独立字母，投影秩无此上端。

**固定阶数。** 记 \(b=(1+e^z)^{-1}\)。对每个固定 \(r\ge2\)，
\[
        \liminf u_r(q(t))\ge
             b\,\frac{b+r(1-b)}{b+(r-1)(1-b)} .                  \tag{LC2}
\]
取 \(I=\{i:\log v_i\ge c/2\}\)，其余主体由 T5 有质量 \(b+o(1)\)，其中最大一项 \(X^{-1/2+o(1)}\)。把 \(I\) 合成一个原子只会使 \(u_r\) 下降。确实固定两项 \(a,b'\) 的和 \(s\)，在余项的 \(e\) 上，
\[
 \frac{u_r}{r}=\frac{e_r+s e_{r-1}+ab'e_{r-2}}
                    {e_{r-1}+s e_{r-2}+ab'e_{r-3}}
\]
按 \(ab'\) 非减，这是相邻对称和的对数凹性，负下标取零。主体固定 \(j\) 阶的对称和为 \(b^j/j!+o(1)\)，代入即得。只有一个大原子时锐利。例如一份首根和 \(M\) 份相同固定正能，\(M\to\infty\)。

\(r=3\) 得 \(b(3-2b)/(2-b)\)，峰心为 \(2/3\)。热时增加时 \(q\) 对前缀的质量单调增，故由二元平滑与有限截断，\(u_3\) 单调非增。任意同形状时刻若已给 \(u_3\le1/10\)，须有
\[
    \liminf L(t/t_*-1)\ \ge\ \log\frac{27+\sqrt{801}}4 .
\]
在峰窗之外用任意略小固定 \(z\) 比较即可。不将此数跨盒传递。

**五点检验。** 对正拉普拉斯谱 \(C\) 在中心 \(t\) 倾斜为概率，假定五个时刻有限，\(h>0\)。给 \(hE\) 加常数得 \(Y\)，使 \(E e^Y=E e^{-Y}=m\)。写 \(Q_h=C(t-h)C(t+h)/C(t)^2\)，则 \(Q_h=m^2\)。由 \(\cosh\sqrt u\) 凸且递增，
\[
 Q_h\ge\cosh^2(h\sigma_t),\quad
 Q_{2h}-(2Q_h-1)^2
   =4Q_h\operatorname{Var}(\cosh Y)+\det\operatorname{Cov}(e^Y,e^{-Y})\ge0 .
                                                               \tag{LC3}
\]
展开两个二阶矩和 \(E e^Ye^{-Y}=1\) 直接得等式。零差要求 \(\cosh Y\) 常数且反向指数均值相等，故是单能或中心等质量的两能，反之也成立。

## 2　增长阶数的下一项

取 \(k\) 为整数，\(k\to\infty,\ k\le X^{1-\epsilon}\)，\(\epsilon>0\) 固定。记
\[
 y_i=v_i^t,\quad I_\lambda=\{i:\log v_i\ge\lambda c\},\qquad
                      0<\lambda<\epsilon .
\]
下面给出的误差 \(X^{o(1)}/k\) 在 \(k\) 太小时未必消失。固定 \(0<\alpha<1\)，取 \(k=X^{\alpha+o(1)}\)，并取 \(\epsilon<1-\alpha\)，即有
\[
 \boxed{\quad
 \frac{k}{X}\Big[F(t)u_{k+1}(q(t))-(X-k)\Big]=
 \sum_{i\in I_\lambda}
       \frac{y_i}{y_i+(X-k)/k}
 +O\!\left(X^{o(1)}(k^{-1}+kX^{\lambda-1})\right).
                  \quad}                                         \tag{LC4}
\]
同一式在上述一般 \(k\) 也成立，只要 \(k\ge 2(|I_\lambda|+1)\)。\(F(t)\) 是原 T1 的共同标度 \(X^t\sum p_i^t\)，可以由同一空间上普通热迹求得，式中不能换成只有相对 \(o(1)\) 精度的峰形极限。

每个核是
\[
 \big[1+\exp(t(w_i-a_k))\big]^{-1},
 \qquad a_k=c-t^{-1}\log((X-k)/k),\qquad a_k/c=\alpha+o(1).
\]
因此对任意 \(\delta>0\) 满足 \(\lambda<1-\alpha-\delta\)，LC4 左端夹在
\[
 \#\{w_i\le(\alpha-\delta)c\}-o(1)
 \quad\text{与}\quad
 \#\{w_i<(\alpha+\delta)c\}+o(1)                                  \tag{LC5}
\]
之间。若有固定相对空窗，按最近整数可在充分大层读回根数。若有边界根，应保留平滑权。只计能量，未将这些根全判为零动量。

LC4 同时给 \(u_{k+1}(q(t))\to b\)，与分析侧首项一致。也可只用 U3 及
\((k+1-h)u_{k+1}\le(k+1)\delta_h\) 的尾计数。该式对每份 \(k+1\) 元子集按至少 \(k+1-h\) 个尾部编号双计数。取 \(h=|I_\lambda|\) 后，\(h=o(k)\)，主体最大一项为 \(X^{-1+\lambda+o(1)}\)，故 \(\delta_k,\delta_h\to b\)。

### 2.1　主体三矩的有符号抵消

记 \(B=I_\lambda^c\)，\(S_j=\sum_{i\in B}y_i^j\)。T2 给 \(H=|I_\lambda|\le V/(\lambda c)^2=X^{o(1)}\)。照 T5 只把截点改成 \(\lambda c\)，取 \(j=1,2,3\) 得
\[
              S_j=X+O(X^{j\lambda+o(1)}).                         \tag{LC6}
\]
确实余项用 \(O((jt)^2 V(1+e^{jt\lambda c}))\) 控制，抽走的常数和一次项用 \(H e^c[1+jt(e^c-1)]\)，包括 \(c\to0\) 的情形。另有 \(0<y_i\le X^{\lambda+o(1)}\) 于 \(B\)。特别
\[
   \sum_B y_i(y_i-1)=O(X^{2\lambda+o(1)}),\qquad
   \sum_B y_i(y_i-1)^2=O(X^{3\lambda+o(1)}).
\]
第一式保留正负号。若先换成绝对和，接近 \(X\) 的高阶数会损失精度。

### 2.2　加权无放回抽样

按权 \(\prod_{i\in S}y_i/e_k(y)\) 取 \(k\) 元子集，\(\pi_i\) 表示包含概率。非负和逐项重排给
\[
 F(t)u_{k+1}(q(t))=\sum_i y_i(1-\pi_i),\qquad
 \pi_i=\frac{y_i}{y_i+R_i},\quad
              R_i=\frac{e_k(y_{\ne i})}{e_{k-1}(y_{\ne i})}.       \tag{LC7}
\]
由 \(S_1\) 及主体最大权，上述对称和均正。下文也适用于事先删去零至两个大编号，抽样数 \(k'\) 取 \(k,k-1,k-2\) 中需要的值。在任一此类表上，抽 \(j-1\) 个后主体剩余质量至少 \(S_1-(j-1)\max_B y\ge X/2\)，所以 \(e_{j-1}/e_j\le2j/X\) 对 \(j\le k\) 成立。

对任一主体项 \(i\) 写 \(\pi_i=y_i l_i\)。令 \(\bar l\) 为 \(l_i\) 按 \(y_i/S_1\) 在主体上的平均。直接删两项有
\[
   0\le l_i\le2k/X,\qquad
   |l_i-l_j|=|y_i-y_j|\frac{e_{k-2}(y_{\ne i,j})}{e_k(y)}
              \le4(k/X)^2 |y_i-y_j| .
\]
从而按加权协方差的两独立样本恒等式，
\[
\begin{split}
 \left|\sum_B(y_i-1)\pi_i\right|
 &\le\bar l\left|\sum_B y_i(y_i-1)\right|
      +\frac1{2S_1}\sum_{i,j\in B}y_i y_j |y_i-y_j|\,|l_i-l_j|\\
 &\le X^{o(1)}\big[(k/X)X^{2\lambda}
                            +(k/X)^2X^{3\lambda}\big].
\end{split}
\]
于是
\[
       \sum_B y_i(1-\pi_i)=X-k+\sum_{I_\lambda}\pi_i+
                                        O(X^{\lambda+o(1)}).       \tag{LC8}
\]
计算任一 \(R_i\)（\(i\in I_\lambda\)）时，删去 \(i\)，改抽 \(k-1\) 个，用 LC8 的同一证明。剩下大项的未抽期望至多 \(H\cdot O(X/k)\)，因为在每份还删去一项的谱上
\(e_{k-1}/e_{k-2}\le S_1/(k-1-H)\) 由尾计数直接得出。因此
\[
          kR_i=X-k+O(X^{\lambda+o(1)}+X^{1+o(1)}/k).
\]
结合 LC7–8，大项各自的附加量为
\((k/X)[\pi_i+y_i(1-\pi_i)]=\pi_i(k+kR_i)/X\)。
将 \(R_i\) 换回 \((X-k)/k\) 的绝对误差由相对误差控制，求和再用 \(H=X^{o(1)}\) 即得 LC4。所有公式只对有限阶非负可和权取和，或可先截断再按主导收敛取限。

若以 \(F\) 和 \(u_{k+1}\) 的近似数代入，则至少须控制其乘积的绝对误差为 \(o(X/k)\) 才能沿用 LC5 的取整保证。三迹入口本身不提供这么多阶数，不能把计数公式当作已有的低温不等式。
