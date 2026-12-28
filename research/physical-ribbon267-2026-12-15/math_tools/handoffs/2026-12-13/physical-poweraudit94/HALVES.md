# 同一个远片后验等价于一座桥的二元检验

沿用 [BRIDGE](BRIDGE.md) 的三片 \(0,l,R-l-\delta\)，
令 \(M=R-2l-\delta>0\)，\(A=K_l,\ B=K_{l+\delta},\ P=K_M\)，
\(Z=\operatorname{Tr} K_R\)，记 \(T_{\rm far}=T(l,M)\)。
以下均为有限格。先给一个保留远弧中点的双向比较，
再给一个只给定起点的单向上端。

## 1　同一真实圆的条件桥

若 \(M/2\) 是实际格长，令 \(Q=K_{M/2}\)。
把远弧的中点片 \(v\) 加入显示，第一张片仍为 \(z\)。
给定 \(z,v\) 后，后两张备选片来自独立的两座桥，其分别的条件律为
\[
 \rho(dx)=\frac{A(z,x)Q(x,v)}{K_{l+M/2}(z,v)}\,dx,\qquad
 \lambda(dx)=\frac{B(z,x)Q(x,v)}{K_{l+\delta+M/2}(z,v)}\,dx .
\]
共同端点的概率为
\[
       d\pi=Z^{-1}K_{l+M/2}(z,v)K_{l+\delta+M/2}(z,v)\,dz\,dv.
\]
两个热长恰好是 \(R/2-\delta/2,\ R/2+\delta/2\)，
二者在同一张原圆中调用。
交换两栏后新增中点的条件律不变，所以原后验精确给出
\[
 \begin{split}
 T_{\rm far}
   &=\mathbb E_{\pi}T(\rho\otimes\lambda,\lambda\otimes\rho),\\
 \boxed{\qquad
       \mathbb E_{\pi}T(\rho,\lambda)
        \ \le\ T_{\rm far}\ \le\ 2\mathbb E_{\pi}T(\rho,\lambda).
       \qquad}                                                    \tag{V1}
 \end{split}
\]
下端由只保留一张候选片得到。上端固定 \(z,v\)，
令 \(W=d\lambda/d\rho\)，在 \(\rho\) 下有均值一。
两张独立样本后的后验平方为
\(\frac12\mathbb E_\rho q(W,W')\)，其中 \(q(x,y)=(x-y)^2/(x+y)\)。
由 [BRIDGE (Z2)](BRIDGE.md) 或 [QUARTERS (108)](../physical-speed94/QUARTERS.md)
的证明，此式至多 \(\mathbb E_\rho q(W,1)=2T(\rho,\lambda)\)。
这一步不用假设端点固定以后各空间位置独立。

因此在 [LOCAL (L2)](LOCAL.md) 的同一条件下，
只需上控一张桥内点区分左右两臂的后验平方。
具体可在同一真实原圆保留 \(0,l+M/2\) 两个端点，
另投公平位，只展示位于 \(l\) 或 \(R-l-\delta\) 的一张片，
让读数判断它来自哪一臂。若其完整后验平方均值的顺序下极限为零，
则有 (L2) 的共同隙。需要对齐时可取一个固定物理偶步长，
或在 (L2) 中取趋零的偶数格步。这里只对精确端点比较，
未将 (V1) 的条件独立性直接移到粗化层。

## 2　只给定起点，可任选一个方向换热时长

此节无需 \(M/2\) 对齐，但要求 \(P\) 算子半正定。
固定第一片 \(z\)。取 \(x=A(z,\cdot),\ y=B(z,\cdot)\)，
记 \(a=\langle x,P x\rangle=K_{R-\delta}(z,z)\)，
\(b=\langle x,P y\rangle=K_R(z,z)\)，
\(c=\langle y,P y\rangle=K_{R+\delta}(z,z)\)。
定义四个概率密度，乘积均为逐点取值，
\[
    \rho_-=\frac{x(Px)}a,\qquad
    \lambda_-=\frac{y(Px)}b,\qquad
    \rho_+=\frac{y(Py)}c,\qquad
    \lambda_+=\frac{x(Py)}b .
\]
给定同一 \(z\) 的三片公平交换后验平方 \(T_z\) 满足
\[
 \boxed{\qquad
           T_z\le2\min\!\big(T(\lambda_-,\rho_-),T(\lambda_+,\rho_+)\big).
         \qquad}                                                  \tag{V2}
\]
\(\lambda_\pm\) 属真实 \(R\) 圆，\(\rho_\pm\) 属相邻的 \(R\pm\delta\) 圆，
两两各保留一臂。积分 \(z\) 时必须使用 \(b\,dz/Z\)。
(V2) 与 [ANCHOR (117)](../physical-speed94/ANCHOR.md) 的做法相同，
这里不要求 \(P x=y\)，故可用于固定物理不对称量一。

事实上，写 \(r=y/x\)，\(h_t=y e^{-tr}\)。按调和平均积分式，
\[
     1-T_z=\frac2b\int_0^\infty\langle h_t,P h_t\rangle\,dt
          \ge \frac2{ab}\int_0^\infty\langle h_t,Px\rangle^2dt
          =\mathbb E_{\rho_-}\frac{2WW'}{W+W'},
       \qquad W=\frac{a\,r}{b}.
\]
右端用两份独立的 \(W\)，且 \(W\rho_-=\lambda_-\)。
同第 1 节得负号上端。对调 \(x,y\) 即得正号上端。
这里没有把相邻两圆的时间片当作在两个独立起点上抽取。

## 3　短换序可用的多项式版本

沿 [LOCAL §5](LOCAL.md)，若 \(0<\delta_R\le1\)，
\(\delta_R\ge R^{-\alpha-o(1)}\)，
\(\ell=C\log R+O(1)\)，存在低于 \((3/2-\alpha)/C\) 的正谱，
则两带移动本身有 \(T_{\rm move}\ge c>0\)。
此时也可使用 [THREE (97)](../physical-speed94/THREE.md) 的**近片**换序，
交换的是 \(\ell,\ell+\delta_R\)。
两带总宽 \(O(1+\ell)\)，故其近、远空弧条件在充分大盒上均成立。
在 (97) 先取固定 \(k\) 大到 \(2e^{-k}<c/2\)。
由 [COOL (11)–(12)](../../2026-12-12/physical-cooling85/COOL.md)
和对数凸性，固定盒上所有充分细的格有
\[
   J\le S(R-\delta_R)-S(R)
        \le \frac{2\delta_R}R\,[S(R/2)-S(R)]
        \le C_1 R\delta_R .
\]
于是
\[
                    T(\ell,\delta_R)\ge\frac{c'}{1+R\delta_R}.       \tag{V3}
\]
固定 \(\delta_R=1\) 时，(V3) 可按 COARSE3 的同一 \(m\) 下传，
因为三处的最小距离一仍远大于读锥，且误差比 \(R^{-1}\) 小。
所以若 \(R T_m(\ell,1)\) 的两层下极限为零，则 \(\Delta_*\ge3/(2C)\)。
若只读真实格且取 \(\delta_R\) 为 \(1/R\) 的格步逼近，
则 \(T(\ell,\delta_R)\) 定性趋零即给 \(\Delta_*\ge1/(2C)\)。
后一情形的两片间距在缩短，未沿用固定间距的层数选择。
