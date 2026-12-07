!> Pure-Fortran zero-allocation counter-based RNG (SplitMix64 / Stafford Mix13).
!> 実行順序・rank・thread に依存せず、(seed, counter, draw) だけで値が決まる。
module bem_counter_rng
  use bem_kinds, only: dp, i32, i64
  implicit none
  private

  public :: counter_uniform
  public :: counter_uniforms
  public :: counter_stream_type
  public :: counter_key
  public :: pcg64_open_uniform
  public :: open_uniform_from_double53
  public :: counter_child_id

  integer(i64), parameter :: mask16 = 65535_i64
  integer(i64), parameter :: mask32 = 4294967295_i64
  integer(i64), parameter :: murmur_c1 = int(z'cc9e2d51', i64)
  integer(i64), parameter :: murmur_c2 = int(z'1b873593', i64)
  integer(i64), parameter :: murmur_n = int(z'e6546b64', i64)
  integer(i64), parameter :: fmix_c1 = int(z'85ebca6b', i64)
  integer(i64), parameter :: fmix_c2 = int(z'c2b2ae35', i64)
  !> Stafford Mix13 64-bit bijective mixer constants (SplitMix64), split into 16-bit limbs for overflow-free i64 math.
  integer(i64), parameter :: sm_m1_0 = int(z'e5b9', i64), sm_m1_1 = int(z'1ce4', i64)
  integer(i64), parameter :: sm_m1_2 = int(z'476d', i64), sm_m1_3 = int(z'bf58', i64)
  integer(i64), parameter :: sm_m2_0 = int(z'11eb', i64), sm_m2_1 = int(z'1331', i64)
  integer(i64), parameter :: sm_m2_2 = int(z'49bb', i64), sm_m2_3 = int(z'94d0', i64)
  !> Golden-ratio odd Weyl increment constant 0x9e3779b97f4a7c15 in 16-bit limbs.
  integer(i64), parameter :: gr_0 = int(z'7c15', i64), gr_1 = int(z'7f4a', i64)
  integer(i64), parameter :: gr_2 = int(z'79b9', i64), gr_3 = int(z'9e37', i64)
  !> 4 系統の Murmur3 seed（鍵の 4 つの 32 bit 語）。
  integer(i64), parameter :: lane_seed(4) = [int(z'9e3779b9', i64), int(z'7f4a7c15', i64), &
                                             int(z'f39cc060', i64), int(z'5ced1c2b', i64)]
  real(dp), parameter :: inv_two53 = 1.0_dp/9007199254740992.0_dp

  !> 1 つの (seed, counter) の draw を連番で引くスタック常駐ストリーム（ヒープ確保なし）。
  type :: counter_stream_type
    private
    integer(i64) :: state = 0_i64
    integer(i64) :: inc = 1_i64
  contains
    procedure :: open => open_counter_stream
    procedure :: next_uniform => counter_stream_next_uniform
    procedure :: close => close_counter_stream
  end type counter_stream_type

contains

  !> (seed, counter) の draw `first_draw .. first_draw + size(uniforms) - 1` をまとめて返す。
  subroutine counter_uniforms(seed, counter, first_draw, uniforms)
    integer(i32), intent(in) :: seed
    integer(i64), intent(in) :: counter(:), first_draw
    real(dp), intent(out) :: uniforms(:)
    type(counter_stream_type) :: stream
    integer :: i

    call stream%open(seed, counter, first_draw)
    do i = 1, size(uniforms)
      uniforms(i) = stream%next_uniform()
    end do
    call stream%close()
  end subroutine counter_uniforms

  !> (seed, counter) のストリームを開き、`first_draw` 回進めた位置に置く。
  subroutine open_counter_stream(self, seed, counter, first_draw)
    class(counter_stream_type), intent(inout) :: self
    integer(i32), intent(in) :: seed
    integer(i64), intent(in) :: counter(:), first_draw
    integer(i64) :: state_seed, stream

    if (first_draw < 0_i64) error stop 'counter_uniform draw must be >= 0.'
    call counter_key(seed, counter, state_seed, stream)
    self%inc = stream_increment(stream)
    self%state = add64(state_seed, mul64(self%inc, first_draw))
  end subroutine open_counter_stream

  !> 次の draw を (0, 1) で返す。
  real(dp) function counter_stream_next_uniform(self) result(uniform)
    class(counter_stream_type), intent(inout) :: self
    integer(i64) :: z

    z = splitmix64_mix(self%state)
    self%state = add64(self%state, self%inc)
    uniform = open_uniform_from_double53(real(shiftr(z, 11), dp)*inv_two53)
  end function counter_stream_next_uniform

  !> ストリームをリセットする（ヒープ解放不要）。
  pure subroutine close_counter_stream(self)
    class(counter_stream_type), intent(inout) :: self

    self%state = 0_i64
    self%inc = 1_i64
  end subroutine close_counter_stream

  !> (seed, counter, draw) で決まる (0, 1) の一様乱数。
  real(dp) function counter_uniform(seed, counter, draw) result(uniform)
    integer(i32), intent(in) :: seed
    integer(i64), intent(in) :: counter(:), draw
    integer(i64) :: state_seed, stream

    call counter_key(seed, counter, state_seed, stream)
    uniform = pcg64_open_uniform(state_seed, stream, draw)
  end function counter_uniform

  !> seed と counter から (初期状態 seed, stream) を作る。
  pure subroutine counter_key(seed, counter, state_seed, stream)
    integer(i32), intent(in) :: seed
    integer(i64), intent(in) :: counter(:)
    integer(i64), intent(out) :: state_seed, stream
    integer(i64) :: lanes(4)
    integer :: lane

    do lane = 1, 4
      lanes(lane) = murmur3_tuple(lane_seed(lane), int(seed, i64), counter)
    end do
    state_seed = ior(shiftl(lanes(1), 32), lanes(2))
    stream = ior(shiftl(lanes(3), 32), lanes(4))
  end subroutine counter_key

  !> 親の乱数 id と子の番号から、衝突しにくい 63 bit の子 id を作る（二次電子などの派生粒子用）。
  pure integer(i64) function counter_child_id(parent_id, ordinal) result(child_id)
    integer(i64), intent(in) :: parent_id, ordinal
    integer(i64) :: hi, lo

    hi = murmur3_tuple(lane_seed(1), parent_id, [ordinal, 4099_i64])
    lo = murmur3_tuple(lane_seed(2), parent_id, [ordinal, 4099_i64])
    child_id = iand(ior(shiftl(hi, 32), lo), huge(0_i64))
  end function counter_child_id

  !> (state_seed, stream) の draw 番目の値を (0, 1) で返す（スタック完結・ヒープ確保なし）。
  real(dp) function pcg64_open_uniform(state_seed, stream, draw) result(uniform)
    integer(i64), intent(in) :: state_seed, stream, draw
    integer(i64) :: inc, z

    if (draw < 0_i64) error stop 'counter_uniform draw must be >= 0.'
    inc = stream_increment(stream)
    z = splitmix64_mix(add64(state_seed, mul64(inc, draw)))
    uniform = open_uniform_from_double53(real(shiftr(z, 11), dp)*inv_two53)
  end function pcg64_open_uniform

  !> 53 bit 格子値 raw = k/2^53（k = 0..2^53-1）を (0, 1) へ写す。
  pure real(dp) function open_uniform_from_double53(raw) result(uniform)
    real(dp), intent(in) :: raw
    real(dp), parameter :: half_ulp = 0.5_dp/9007199254740992.0_dp
    real(dp), parameter :: largest_below_one = nearest(1.0_dp, -1.0_dp)

    uniform = min(raw + half_ulp, largest_below_one)
  end function open_uniform_from_double53

  !> Full-period odd 64-bit Weyl increment derived from stream key.
  pure integer(i64) function stream_increment(stream) result(inc)
    integer(i64), intent(in) :: stream
    integer(i64) :: golden

    golden = ior(ior(gr_0, shiftl(gr_1, 16)), ior(shiftl(gr_2, 32), shiftl(gr_3, 48)))
    inc = ior(ieor(shiftl(stream, 1), golden), 1_i64)
  end function stream_increment

  !> Stafford Mix13 bijective 64-bit finalizer (SplitMix64) without signed overflow.
  pure integer(i64) function splitmix64_mix(z0) result(z)
    integer(i64), intent(in) :: z0

    z = ieor(z0, shiftr(z0, 30))
    z = mul64_const(z, sm_m1_0, sm_m1_1, sm_m1_2, sm_m1_3)
    z = ieor(z, shiftr(z, 27))
    z = mul64_const(z, sm_m2_0, sm_m2_1, sm_m2_2, sm_m2_3)
    z = ieor(z, shiftr(z, 31))
  end function splitmix64_mix

  !> Overflow-free 64-bit addition mod 2^64 via 16-bit limbs.
  pure integer(i64) function add64(a, b) result(r)
    integer(i64), intent(in) :: a, b
    integer(i64) :: c0, c1, c2, c3

    c0 = iand(a, mask16) + iand(b, mask16)
    c1 = iand(shiftr(a, 16), mask16) + iand(shiftr(b, 16), mask16) + shiftr(c0, 16)
    c2 = iand(shiftr(a, 32), mask16) + iand(shiftr(b, 32), mask16) + shiftr(c1, 16)
    c3 = iand(iand(shiftr(a, 48), mask16) + iand(shiftr(b, 48), mask16) + shiftr(c2, 16), mask16)
    r = ior(ior(iand(c0, mask16), shiftl(iand(c1, mask16), 16)), &
            ior(shiftl(iand(c2, mask16), 32), shiftl(c3, 48)))
  end function add64

  !> Overflow-free 64-bit multiplication mod 2^64 via 16-bit limbs.
  pure integer(i64) function mul64(a, b) result(r)
    integer(i64), intent(in) :: a, b
    integer(i64) :: a0, a1, a2, a3, b0, b1, b2, b3, p0, p1, p2, p3

    a0 = iand(a, mask16); a1 = iand(shiftr(a, 16), mask16)
    a2 = iand(shiftr(a, 32), mask16); a3 = iand(shiftr(a, 48), mask16)
    b0 = iand(b, mask16); b1 = iand(shiftr(b, 16), mask16)
    b2 = iand(shiftr(b, 32), mask16); b3 = iand(shiftr(b, 48), mask16)
    p0 = a0*b0
    p1 = a0*b1 + a1*b0 + shiftr(p0, 16)
    p2 = a0*b2 + a1*b1 + a2*b0 + shiftr(p1, 16)
    p3 = iand(a0*b3 + a1*b2 + a2*b1 + a3*b0 + shiftr(p2, 16), mask16)
    r = ior(ior(iand(p0, mask16), shiftl(iand(p1, mask16), 16)), &
            ior(shiftl(iand(p2, mask16), 32), shiftl(p3, 48)))
  end function mul64

  !> Overflow-free 64-bit multiplication by a constant given in 16-bit limbs.
  pure integer(i64) function mul64_const(a, b0, b1, b2, b3) result(r)
    integer(i64), intent(in) :: a, b0, b1, b2, b3
    integer(i64) :: a0, a1, a2, a3, p0, p1, p2, p3

    a0 = iand(a, mask16); a1 = iand(shiftr(a, 16), mask16)
    a2 = iand(shiftr(a, 32), mask16); a3 = iand(shiftr(a, 48), mask16)
    p0 = a0*b0
    p1 = a0*b1 + a1*b0 + shiftr(p0, 16)
    p2 = a0*b2 + a1*b1 + a2*b0 + shiftr(p1, 16)
    p3 = iand(a0*b3 + a1*b2 + a2*b1 + a3*b0 + shiftr(p2, 16), mask16)
    r = ior(ior(iand(p0, mask16), shiftl(iand(p1, mask16), 16)), &
            ior(shiftl(iand(p2, mask16), 32), shiftl(p3, 48)))
  end function mul64_const

  !> seed と整数組を 32 bit 語の列として Murmur3_x86_32 にかける。
  pure integer(i64) function murmur3_tuple(lane, seed, counter) result(h)
    integer(i64), intent(in) :: lane, seed, counter(:)
    integer :: j
    integer(i64) :: nwords

    h = lane
    call murmur3_word(h, iand(seed, mask32))
    call murmur3_word(h, iand(shiftr(seed, 32), mask32))
    do j = 1, size(counter)
      call murmur3_word(h, iand(counter(j), mask32))
      call murmur3_word(h, iand(shiftr(counter(j), 32), mask32))
    end do
    nwords = 2_i64*int(size(counter) + 1, i64)
    h = ieor(h, iand(4_i64*nwords, mask32))
    h = fmix32(h)
  end function murmur3_tuple

  pure subroutine murmur3_word(h, word)
    integer(i64), intent(inout) :: h
    integer(i64), intent(in) :: word
    integer(i64) :: k

    k = mul32(word, murmur_c1)
    k = rotl32(k, 15)
    k = mul32(k, murmur_c2)
    h = ieor(h, k)
    h = rotl32(h, 13)
    h = iand(mul32(h, 5_i64) + murmur_n, mask32)
  end subroutine murmur3_word

  pure integer(i64) function fmix32(h0) result(h)
    integer(i64), intent(in) :: h0

    h = h0
    h = ieor(h, shiftr(h, 16))
    h = mul32(h, fmix_c1)
    h = ieor(h, shiftr(h, 13))
    h = mul32(h, fmix_c2)
    h = ieor(h, shiftr(h, 16))
  end function fmix32

  !> 32 bit 語どうしの積 mod 2^32。b を 16 bit に分けて部分積を 2^48 未満に保つ。
  pure integer(i64) function mul32(a, b) result(r)
    integer(i64), intent(in) :: a, b
    integer(i64) :: b_lo, b_hi, t

    b_lo = iand(b, 65535_i64)
    b_hi = iand(shiftr(b, 16), 65535_i64)
    t = iand(a*b_hi, 65535_i64)
    r = iand(shiftl(t, 16) + a*b_lo, mask32)
  end function mul32

  pure integer(i64) function rotl32(x, s) result(r)
    integer(i64), intent(in) :: x
    integer, intent(in) :: s

    r = iand(ior(shiftl(x, s), shiftr(x, 32 - s)), mask32)
  end function rotl32

end module bem_counter_rng
