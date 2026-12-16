# 同一次换序的有限格中心差分式

这是 [FLIP](FLIP.md) 的第二条证明。
先在有限格完整保留两条带的位移，后取导数。
第 1–3 节无需谱导数、格点正性包络或任何邻圆 Hellinger 估计。

## 1　正格上的确切不等式

取一张真实 \(R\) 圆，\(l,\tau\) 为格长，\(0<\tau<l<R/2\)，有对径片。
两条完整带之间空臂 \(b,d\ge l\)，宽度 \(w_1,w_2\) 满足
\(b+d+w_1+w_2=R\)。各带真实内部路径不变。
\(\mu_\pm\) 为将空臂改成 \(b\pm\tau,d\mp\tau\) 后的两带联合概率。
令 \(\bar\mu=(\mu_++\mu_-)/2\)。
\(T_\nabla,T_*\) 是 [FLIP (X1)](FLIP.md) 同一只交换位的量，
取三片 \(0,l-\tau,R-l-\tau\)。
记
\[
 Q_u=\frac{K_{u+\tau}-K_{u-\tau}}{2\tau},\qquad
 W_u=\frac{K_{u+\tau}+K_{u-\tau}}2,\qquad
 E_l(\tau)=\|Q_l\|_{\rm HS}^2/Z,\qquad
             c_d=1+\mathbf1_{\{d<R/2\}} .
\]
这里 \(Z=\operatorname{Tr}K_R\)。
任意实读数 \(U\) 满足精确有限格不等式
\[
 \boxed{\quad
 \left|\frac{\mathbb E_{\mu_+}U-\mathbb E_{\mu_-}U}{2\tau}\right|^2
 \le c_d\,\frac{T_\nabla}{\tau^2}
       \left[\operatorname{Var}_{\bar\mu}(U)
                  +4\tau^2 E_l(\tau)\|U\|_\infty^2\right].\quad}      \tag{Y1}
\]
\(T_*\) 可以替代 \(T_\nabla\)。
所有布局的读数仍取自同一原圆。余量系数可在有限格由普通热迹计算，
\[
   4\tau^2 E_l(\tau)=
       [Z(2l-2\tau)-2 Z(2l)+Z(2l+2\tau)]/Z(R).
\]
还可只用 \(\|U-\mathbb E_{\bar\mu}U\|_\infty^2\) 替代 \(4\|U\|_\infty^2\)。
上式用最粗的同号比较。第 4 节给出精确主系数 \(c_d/2\) 的细化结论。

## 2　两个空臂上的同一平方差

在每条真实内带的两端保留片和全部原路径，带内不插入其它权。
把两个空臂核改为 \(W_b,W_d\)，仍除以 \(Z\)，得到有限正测度 \(\Pi_{b,d}\)。
令 \(\phi_u=\tau Q_u/W_u\) 逐点取比。在空臂两端各处读
\(\phi_b,\phi_d\)，都在 \([-1,1]\)。于是
\[
 d\mu_\pm=(1\pm\phi_b)(1\mp\phi_d)d\Pi_{b,d},
         \qquad d\bar\mu=(1-\phi_b\phi_d)d\Pi_{b,d}.
\]
设 \(I_{b,d}=\int(\phi_b-\phi_d)^2d\Pi_{b,d}\)。
给定 \(\lambda\in\mathbb R\)，直接作差并用 Cauchy，
\[
 \tfrac14|\mathbb E_{\mu_+}U-\mathbb E_{\mu_-}U|^2
                   \le I_{b,d}\int|U-\lambda|^2\,d\Pi_{b,d}.        \tag{Y2}
\]
令
\[
    A_u^\circ=\frac1Z\int \frac{Q_u(x,y)^2}{W_u(x,y)}
                                      W_{R-u}(x,y)\,dx\,dy,
        \qquad V_\tau=\frac{\|Q_{R/2}\|_{\rm HS}^2}{Z}.
\]
则
\[
                   I_{b,d}=\tau^2(A_b^\circ+A_d^\circ-2V_\tau).     \tag{Y3}
\]
确实，第一只平方项将其余全部带积分后留
\(K_{w_1} W_d K_{w_2}=W_{R-b}\)。第二只同理。
交叉项约去分母后有
\[
       Z^{-1}\operatorname{Tr}(Q_b K_{w_1} Q_d K_{w_2})=V_\tau .
\]
只需正格转移半群和总长 \(R\)，所以交叉项与两条带的宽度分配无关。

\(A_u^\circ\) 在 \([l,R-l]\) 递减。
给定格步 \(v>0,\ u+v\le R-l\)，在三片有限正测度
\[
       Z^{-1} W_u(z,x) K_v(x,y) W_{R-u-v}(y,z)\,dz\,dx\,dy
\]
下，给定 \(z,y\) 时 \(Q_u(z,x)/W_u(z,x)\) 的条件均值为
\(Q_{u+v}(z,y)/W_{u+v}(z,y)\)。平方积分之差恰为条件方差。
又 \(A_{R/2}^\circ=V_\tau\) 精确成立，故
\[
            I_{b,d}\le c_d\,\tau^2(A_l^\circ-V_\tau)
                             =\tfrac12 c_d\, I .                    \tag{Y4}
\]
末项的 \(I\) 是 [FLIP (X4)](FLIP.md) 的三片平方差，
也可直接在这里取 \(b=d=l,\ w_1=0,\ w_2=R-2l\) 得出。
若宽度零的带按恒等闭合，三片恰是上述一次交换的两个顺序。
两空臂同为 \(l\) 时，\(I_{l,l}\) 对任意 \(w_1+w_2=R-2l\) 都等于 \(I\)。

## 3　只保留真圆的方差

由 (X4)，
\[
   \mathbb E_\omega\Delta=I,\quad
   \mathbb E_\omega\Delta^2
       =\int (1-\phi_x\phi_y)\Delta^2 d\Pi\le2I,
        \quad \Delta=\phi_l(z,y)-\phi_l(z,x).
\]
故 \(I\le2T_\nabla\)。这一步只用真实交换前后三片律。
从 (Y2) 的另一个因子看，
\[
 \int |U-\lambda|^2\,d\Pi_{b,d}
   \le \mathbb E_{\bar\mu}|U-\lambda|^2
        +\tau^2\|U-\lambda\|_\infty^2
                 \frac{\|Q_b\|_{\rm HS}\|Q_d\|_{\rm HS}}{Z}.
\]
这是将 \(\phi_b\phi_d\) 一项按两核逐点取模，再对中间两带按真实权积分，
用 Hilbert–Schmidt Cauchy 和 \(\|K_{w_i}\|_{\rm op}\le1\) 得到。
因 \(Q_b=Q_l K_{b-l}\)，两个范数都不超过 \(\|Q_l\|_{\rm HS}\)。
在 (Y2) 代入 (Y4)，取 \(\lambda=\mathbb E_{\bar\mu}U\) 即得 (Y1)。

## 4　恢复导数并保留一半系数

在固定物理盒的稍短正热时上端下，\(E_l(\tau)\le C_R\)，
\(I=O_R(\tau^2)\) 由 [FLIP §3](FLIP.md) 的
\(\|Q_l^2/W_l\|_{\rm HS}\le C_R\) 即得。
在 (Y2) 中保留 (Y4) 的 \(I\)，只在最后用
\(I\le T_\nabla+C_R\tau^3\)。则
\[
 \left|\frac{\mathbb E_{\mu_+}U-\mathbb E_{\mu_-}U}{2\tau}\right|^2
 \le c_d\,\frac{T_\nabla}{2\tau^2}
                   \operatorname{Var}_{\bar\mu}(U)
                       +C_R\tau\|U\|_\infty^2 .
\]
由正谱幂求三阶导，左边中心差商与导数之差为
\(O_R(\tau^2)\|U\|_\infty\)，其方差项中
\(\operatorname{Var}_{\bar\mu}(U)-\operatorname{Var}_{R,b}(U)
       = O_R(\tau^2)\|U\|_\infty^2\)。
为避免乘一个未知的 \(T_\nabla/\tau^2\)，
先在 (Y2) 右端仍用 \(I/\tau^2\le C_R\) 时替换方差，再代入 (X6)。
这样重新得到 (X2)，无需传播修改过的单边分子。

在原相应用中，直接验证 (X3) 时也可只用 (Y1)。
对固定盒先把两处布局的中心差商逼近到导数信号的一半，
并使方差项和热迹余量之和保留原二矩的同阶上端，
然后取该盒所有充分细的原格。这个版本不需要平方根的时间包络。
