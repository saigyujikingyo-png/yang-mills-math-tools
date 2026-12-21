# 一次换轴联合三份熵，长时压力门槛为 0.7622

采用 [AVERAGE (20)–(31)](AVERAGE.md)、[ENTROPY (36)](ENTROPY.md)。
本页的结论为
\[
 \boxed{\quad
        b(x)\to0,\quad Y=\Lambda(X)\to\infty,\quad I(X)/Y\to c_*<\infty
                 \quad\Longrightarrow\quad c_*>0.7622 .
 \quad}                                                         \tag{40}
\]
这里在任意一列 \(X\to\infty\) 上讨论。故
[ENTROPY (39)](ENTROPY.md) 的三个充分条件中的 \(0.7514\) 都能换成
**\(0.7622\)**，包括等号。实际压力的无条件上端仍未跨过这条线。
下文的实能量不等式附有分数区间证书。符号 \(a,b,c\) 以下只表示三个固定的伸边比例，与 \(b(x)\) 区分。

## 1　把计数差和换轴同时写在同一份正测度上

令 \(a=7/4,\ b=5/6,\ c=3/8\)。
把 \(D_{\mathbf L}\) 在 \((q,1,1)\) 的值简写 \(D_q\)，
\(\mu_q=dD_q\)，\(q=1,a,b,c\)。
[AVERAGE (27)](AVERAGE.md) 对 \(q<1\) 有相应版本
\[
 D_1(qr)\le D_q(r)\le D_1(r/q).
\]
下端由 (25) 直接比较单位立方，上端先与 \((q,q,q)\) 比较再用 (24)。
因此有同一个分位参数测度 \(d\pi\)，四个坐标记为 \(u,v,z,y\)，
边缘测度分别为 \(\mu_1,\mu_a,\mu_b,\mu_c\)，并且
\[
           u/a\le v\le au,\qquad bu\le z\le u/b,\qquad cu\le y\le u/c.
 \tag{41}
\]
每个空间形状只用一次。这里没有假定真实盒的不同能级同时可对角化。

写
\[
 \begin{split}
  S(u)&=(1+u)e^{-u}, \quad
  k_q(u)=e^{-qu}-e^{-u}+(q-1)u e^{-u},\quad
  k_q'(u)=u(e^{-u}-e^{-qu}),\\
  E_q(u,v)&=S(v)-S(u)-k_q(u)-q k_q'(u)/3,\\
  d(q)&=q-1-\log q .
 \end{split}
\]
这里撇号指对 \(q\) 求导。由 (36) 的两个空间之差及对称性，
\[
       \int E_a(u,v)\,d\pi=d(a),\quad
       \int E_b(u,z)\,d\pi=d(b),\quad
       \int E_c(u,y)\,d\pi=d(c).                                \tag{42}
\]
确实，将 \({\cal H}(1,q,1,1)-\log q-{\cal H}(\mathbf1)\)
写成计数差，其值为
\(\int_0^\infty r e^{-r}[D_q(r)-D_1(r)]\,dr\)。
对每个分位，两个阶跃之差的积分为 \(S(v)-S(u)\)，只取 \(q=a\) 为例。
由 (41) 其绝对积分在零端至多 \(C u^2\)，无穷端至多 \(C u e^{-\delta u}\)，可用 (28)，允许交换差积分。另一面由 \(f(q)=J(q,1,1,1)=\frac34(q-1)+R(q)\)、
单位轴偏导 \(1-q f'(q)/3\)，同一量等于
\(d(q)+R(q)+q R'(q)/3\)，得 (42)。

再将 \(J(a,b,1,1)\) 先在第二条边绕 1 作一次 Taylor 展开，保留完整余项，得
\[
 J(a,b,1,1)= f(a)+(b-1)(1-a f'(a)/3)+\int k_b(v)\,d\pi .
\]
交换 \(a,b\) 后也成立，低次部分 \(a+b-7/4-ab/4\) 相消。所以
\[
 \begin{split}
  C(u,v,z)={}&k_b(v)-k_a(z)+k_a(u)-k_b(u)\\
             &-(b-1)a k_a'(u)/3+(a-1)b k_b'(u)/3,\qquad
                         \int C\,d\pi=0 .                         \tag{43}
 \end{split}
\]

## 2　选用的线性组合

令
\[
 \lambda=109/10,\quad\gamma=9/16,\quad\eta=1/40,\quad
 \delta=a-1-\gamma=3/16,\qquad d=1+\lambda(1-b).
\]
将三项 (42) 与同一 (43) 合并为
\[
       K=E_a(u,v)-\lambda[C(u,v,z)+\gamma E_b(u,z)]-\eta E_c(u,y).
\]
本页剩余部分核对
\[
                      K\le 7u e^{-u}                             \tag{44}
\]
在 (41) 的全部范围成立。因此由 (29)
\[
 .0855< d(a)-\lambda\gamma\,d(b)-\eta\,d(c)
         =\int K\,d\pi
         \le 7\int u e^{-u}d\mu_1\le7(c_*-3/4).
\]
因为 \(7\cdot0.0122=0.0854\)，得 (40)。

## 3　逐点化为两条单变量曲线

按指数收集，有
\[
\begin{split}
K={}&A(v)+B(z)-\eta S(y)\\
 &+[-1-\lambda+ad\,u/3]e^{-au}
     +\lambda[1+\gamma+b\delta u/3]e^{-bu}
     +\eta[1-cu/3]e^{-cu}\\
 &-\tfrac43[a+\lambda(a-b)-\lambda\gamma b-\eta c]\,u e^{-u},\\
 A(v)={}&[1+\lambda+dv]e^{-v}-\lambda e^{-bv},\\
 B(z)={}&\lambda\{e^{-az}+[-1-\gamma+\delta z]e^{-z}\}.
\end{split}                                                       \tag{45}
\]
\(S\) 非增，所以 \(y\) 取 \(u/c\)。
\(e^v A'(v)=\lambda b(e^{(1-b)v}-1)-dv\) 严格凸，在零点为零，故在任何正区间内 \(A\) 的最大值位于端点。只需 \(v=u/a,au\) 两条。
\(e^z B'(z)/\lambda=a(1-e^{-(a-1)z})-\delta z\) 严格凹，零点之外只有一个正根 \(z_*\)，
\[
 9.3247<z_*<9.3248,\qquad B(z_*)<0.000184 .
\]
当 \(0\le u\le 7.7\) 时用 \(z=u/b\)；
当 \(7.7\le u\le11.3\) 时用 \(B\le0.000184\)；
当 \(u\ge11.3\) 时用 \(z=bu\)。分段重合点可以任选一侧。

对 \(u\ge24\)，因 \(v\ge24/a\)，比较 \(\lambda e^{(1-b)v}\) 与 \(1+\lambda+dv\) 及其导数，得 \(A(v)\le0\)。另有 \(B(bu)\le\lambda\delta b u e^{-bu}\)。
在 (45) 删除其余负项，保留 \(e^{-cu}\) 那一组的总负贡献，所得上端至多
\[
                 6u e^{-bu}-(u/480)e^{-cu}<0
\]
因为
\(ad/3+\lambda((1+\gamma)/24+b\delta/3)+\lambda\delta b<6\)，
\(\eta(c/3-1/24)=1/480\)，\(e^{(b-c)24}=e^{11}>2880\)。

## 4　有限区间的完全覆盖

在本目录运行

    python3 -B check.py

脚本中 pieces 的每一项是 (45) 采用上述端点后
\(e^u K-7u\) 的一份 \((p+qu)e^{ru}\)，中段 \(B\) 采用常数上端。设和为 \(f\)。
在每个有理端点区间 \([l,h]\)，逐项相加的
\[
 M=\sum \max_{u=l,h}|2rq+r^2(p+qu)|\ e^{\max(rl,rh)}
\]
上控 \(|f''|\)。因此
\[
                   f(u)\le \max(f(l),f(h))+M(h-l)^2/8 .
\]
区间自零开始时，检验 \(f(0)=0,\ f'(0)+Mh\le0\) 即可。未通过此上端就二等分。实际两条曲线分别用 54 和 25 个闭区间通过，最深均为 6 次二分。覆盖的是整个连续区间。

所有运算用整数分数。对 \(0\le x\le64\) 将 \(x/64\) 代入指数前 20 阶，余项至多 \(3(x/64)^{21}/21!\)，每次平方以分母 \(10^{25}\) 向外取整。负指数用倒数。对数以 \((x-1)/(x+1)\) 的奇次级数及几何尾上控，\(x<1\) 先取倒数。脚本只验证显示的标量界与 (44)，热谱的比较仍需 (20)–(31),(36) 的纸面证明。
