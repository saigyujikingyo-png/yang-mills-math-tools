# 热熵保留计数常数项，压力门槛提高到 0.7514

使用 [AVERAGE (20)–(31)](AVERAGE.md) 的正谱平均。下述方法只在两个空间比例之间插入一次计数比较，替代 [DUAL](DUAL.md) 的两条长边法。先证明
\[
                   \boxed{\,c>0.7514\,}                            \tag{35}
\]
再说明在普通压力上的应用。

## 1　消去首指数的线性项

对 \(\ell=(t,\mathbf L)\)，\(V=\prod L_i\)，定义
\[
 {\cal H}(t,\mathbf L)=J(t,\mathbf L)-t\,\partial_t J(t,\mathbf L).
\]
\(J=G+\frac12\sum\log \ell_i\)，这里的量是线性平均后的一阶变换。
由 (26) 有
\[
 \boxed{\quad
 {\cal H}(t,\mathbf L)=\log V+c_0+
     \int_0^\infty t^2 u e^{-tu} D_{\mathbf L}(u)\,du ,
 \qquad c_0=\tfrac12\int_0^\infty v e^{-v}\log v\,dv-\tfrac12 .
 \quad}                                                          \tag{36}
\]

仔细核对零能端。对有限的 \(X\)，先按
\((1-t\partial_t){\cal G}_X\) 作变换。把包含首指数的正和
\(e^{t a_{\mathbf L}}\sum(1+t(w_i-a_{\mathbf L}))e^{-tw_i}\)
换成 \(\sum(1+t w_i)e^{-tw_i}\)，误差在乘权平均后趋零。
这是因为 \(e^s(1-s)-1=O(s^2)\)，其余项用 (21),(22) 得
\(O(Y^{-1}\int(b(x-h)^2+b(x-h){\cal L}_h))=o(1)\)。
由
\(\int_{w_i}^\infty t^2 u e^{-tu}du=(1+t w_i)e^{-tw_i}\)，
余项正好是 \(\int t^2u e^{-tu} C_{\mathbf L,X}(u)\,du\)。
这里没有把计数中的常数项删掉。

可在积分中取极限。确实
\[
 |\mathbf1_{\{w\le u\}}-e^{-t w/2}|
 \le C_t(1+u^{-1})e^{tu/2}
              (e^{-t w/4}-e^{-t w/2}),\qquad u>0 .
\]
对 \(w\le u\) 取两者之比至多 \(1+e^{t u/4}\)；
对 \(w>u\) 至多 \(1/(e^{tu/4}-1)\)。
由 (21),(22) 及计数定义，
\(|C_{\mathbf L,X}(u)|\le C(1+u^{-1})e^{tu/2}\)。
故积分核在零端和无穷端都给一致可积上端。
代 (26) 及 \(J-G\)，得到 (36)。这一步也解释了为何不直接对一阶热能积分声称零端没有质量损失。

## 2　只用一次伸边

令 \(q=10/9,\ w=1/q=9/10\)。由 (27)，\(D_q(u)\le D_1(qu)\)。
在 (36) 中用右端、再换积分变量，得
\[
 {\cal H}(1,q,1,1)-\log q\le{\cal H}(w,1,1,1).
\]
写 \(f(t)=J(t,1,1,1)=\tfrac34(t-1)+R(t)\)。
因为 \(J(e^s\ell)=J(\ell)+3s\)，在 \((q,1,1,1)\) 的任意一根单位轴上，偏导等于 \(1-q f'(q)/3\)。从而
\[
 q-1-\log q\le
            R(w)-wR'(w)-R(q)-\tfrac q3 R'(q).                     \tag{37}
\]
比较 [DUAL (33)](DUAL.md)，这里分隔量从五次变为二次；额外信息来自计数常数项在不同空间形状之间的固定关系。

## 3　逐能量的检验

取 \(z=7/40\)。按 (30) 展开，(37) 的右端是
\(\int h(u) u e^{-u}\,d\mu_1(u)\)，其中
\[
 h(u)=\left(\tfrac9{10}+\tfrac1u\right)e^{u/10}
            +\left(\tfrac{10}{27}-\tfrac1u\right)e^{-u/9}
            -\tfrac{40}{27}.
\]
对所有 \(u>0\) 有
\[
                   h(u)\le3.37+
                    7.3\cdot10^{-6}\,\frac{k_z(u)}{u e^{-u}}.     \tag{38}
\]
以下有限小数按有理数看待。先将两份 \(1/u\) 的差写成
\(\int_{-1/9}^{1/10}e^{vu}dv\)，知 \(h\) 凸，\(h(0+)=0\)，\(h(15)<3\)。
所以只需核对 \(u\ge15\)。此时第二项递减，因为
\(1/u^2< (10/27-1/u)/9\)。
第一项用 \((29/30)e^{u/10}\) 上控。令
\[
  f_0(u)=\tfrac{29}{30}e^{u/10},\quad g_0(u)=e^{33u/40}/u,\quad
  U_*=87/5,\qquad \theta=\frac{1/10}{33/40-1/U_*}.
\]
\(\log f_0-\theta\log g_0\) 在 \(U_*\) 取最大值，\(0<\theta<1\)，故
\[
 f_0(u)\le (1-\theta) f_0(U_*)+
                 \theta f_0(U_*)g_0(u)/g_0(U_*).
\]
有
\[
 \begin{split}
 (1-\theta) f_0(U_*)+
          (\tfrac{10}{27}-\tfrac1{15}) e^{-5/3}-\tfrac{40}{27}
       &< 3.366,\\
 \theta f_0(U_*)/g_0(U_*)&<7.28\cdot 10^{-6}.
 \end{split}
\]
最后用 \(g_0(u)=k_z(u)/(u e^{-u})+1/u+33/40\)，得 (38)。
所有数值可用本目录 check.py 的分数级数直接验证，无需取能量网格。

若 \(c\le0.7514\)，则 (29) 给 \(m\le0.0014\)，(31) 给 \(R(z)<138\)。于是
\[
 .00575<q-1-\log q\le3.37m+7.3\cdot10^{-6}R(z)
                           < .005726,
\]
矛盾，得到 (35)。

## 4　应用于 R7

若反设无共同正隙且 \(b\to0\)，[伸盒 (21)](../physical-seed89/THREE.md) 已推出
\(\Lambda\to\infty\)。所以
\(\liminf I(X)/\Lambda(X)\ge0.7514\)。
事实上等号也不可能，因为可取达到下极限的序列送入 (35)。
在 [FRONTIER (R7)](../physical-superlinear90/FRONTIER.md)
中，沿用该页分母 \(D(X)\) 及其证明中的两个必要下端，
\(D(X)\le\Lambda(X)+O(1)\)。
故下列任一项足以在指定原提取上得到每个支撑相的共同正隙：
\[
 \boxed{\begin{aligned}
 b\to0,\quad &\liminf I(X)/(1+\Lambda(X))\le0.7514,\\
 b>0,\quad b\to0,\quad &\liminf I(X)/D(X)\le0.7514,\\
 b(x)\le x^{-1+o(1)},\quad &\liminf I(X)/\log X\le0.7514.
 \end{aligned}}                                                  \tag{39}
\]
有有限零点直接用 (20) 的伸盒原文。第三行只用 \(D(X)\) 的第一项，即第 89 轮整数穿越的下端。只有第二行中分母的 \(17/48\) 那部分依赖第 90 轮的放大。

此处提高了无共同隙所需的压力成本。对真实 \(b\) 的冷端上界还需要独立估计。
