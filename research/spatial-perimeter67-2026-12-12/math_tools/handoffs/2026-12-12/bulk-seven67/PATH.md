# 全奇偶片的有限 Wilson 轨迹积分

[SWEEP (743)–(744)](SWEEP.md) 在完整奇偶更新时还可直接用未除真空的原 Wilson 积分。此页不需要粗格观测。设 \(L=R/a=2J\)，原单时间步空间片转移为 \(K_\beta\)，含两侧磁半权和所有时间边的 Gauss 积分。以
\[
    C_\beta(x,y)=\prod_{j\in\mathbb Z/J}
                   K_\beta(x_j,y_j)K_\beta(y_j,x_{j+1}),
       \qquad
    D_\beta(x)=\prod_{j\in\mathbb Z/J} K_\beta^2(x_j,x_{j+1})
                                                                    \tag{798}
\]
表示偶片列 \(x\) 与奇片列 \(y\) 的共同权和单侧权。\(K_\beta^2\) 是转移的算子平方，即中间完整原片及两层时间键都按原律积分。它不是 \(K_\beta(x,x')\) 的数值平方。每一张片的底测度是所有正空间边的概率 Haar 乘积。直接得到
\(\int C_\beta(x,y)dy=D_\beta(x)\)，
\(\int C_\beta(x,y)dx=D_\beta(y)\)。
原配分为两者共同积分，记 \(Z\)。条件核按 \(C_\beta/D_\beta\) 归一。

取任意空间平移与两步原时间平移的组合 \(\sigma\)。对 \(n\ge1\)，
\[
 \boxed{\quad
  {\cal A}_n(\sigma,\beta)=\operatorname{Tr}(\tau_\sigma S_e^n)
   =\int
       \prod_{l=0}^{n-1}
       \frac{C_\beta(x^l,y^l) C_\beta(x^{l+1},y^l)}
            {D_\beta(x^l)D_\beta(y^l)}
                    \prod_l dx^l dy^l,\qquad x^n=\sigma x^0 .
       \quad}                                                      \tag{799}
\]
平移约定相反时同时换为逆元。确实 \(x^l\to y^l\to x^{l+1}\) 为两次条件核。将核从 \(D_\beta(x)dx/Z\) 的空间共轭到 Haar 空间，各步平方根端因子绕一圈相消，\(D_\beta\) 对 \(\sigma\) 不变。或先用两项交叉 Hilbert–Schmidt 核的迹公式，再把剩余 \(2n-2\) 项并入。有限格密度有正下界，所有积分合法。右侧为正。对 \(\sigma\) 取均匀平均正是 \(\operatorname{Tr}D_e S_e^n\)。未平均时 \(\sigma=1\) 给完整迹。

(799) 对 \(K_\beta\) 的任意公共正倍率完全不变。若 \(K_\beta(x,y)\) 替换为 \(f(x)K_\beta(x,y)f(y)^{-1}\)，实际物理时间周期已逐项闭合，也保持不变。不过这一代换一般破坏对称的正自伴表示，此处仅作积分的代数检查。各 \(C_\beta\) 都是原时间上的整圈，不在人工更新之间增添独立 Wilson 侧墙。

## 沿原作用的有符号积分

令 \(E_\beta^{(r)}(z,z')\) 为原 \(r\) 时间步桥给定两端完整片后，内含的 Wilson 作用（不含 \(\beta\)）条件均值。两端磁项各半。则
\[
       \partial_\beta\log K_\beta^r(z,z')=-E_\beta^{(r)}(z,z')
                        \quad(r=1,2).
\]
记
\(A_\beta(x,y)=\sum_j[E_\beta^{(1)}(x_j,y_j)+E_\beta^{(1)}(y_j,x_{j+1})]\)，
\(B_\beta(x)=\sum_j E_\beta^{(2)}(x_j,x_{j+1})\)。
用 (799) 的真实正积分作归一概率。若取扭转平均，则先把 \(\sigma\) 也作为该积分的变量，按归一后的后验求期望。无扭转或取上述平均时都得
\[
 \boxed{\quad
 \log\operatorname{Tr}D_e S_e^n
    =\int_0^\beta E_u
         \sum_{l=0}^{n-1}\!\left[
       B_u(x^l)+B_u(y^l)-A_u(x^l,y^l)-A_u(x^{l+1},y^l)
                                    \right]du .
       \quad}                                                      \tag{800}
\]
无扭转时 \(D_e=I\)。每一个 \(u\) 同时用于两种桥。因为 \(u=0\) 处所有权均为一，右侧不另加常数。各正、负号内的原时间步数恰好相等，任何每步常数都消去。所用期待有共同归一，不能把两个各自独立的整圈期望相减。式 (800) 可直接取代 (742) 中的完整片轨迹迹对数。还没有取得指定弱裸耦合和物理长时上的所需上端。
