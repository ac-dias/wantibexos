!===============================================================================
! 2d_bz_subs.f90
!
! Subrotinas para:
!   1) calcular os vetores da rede reciproca (rec_lattice)
!   2) contar os pontos k da ZB 2D completa (count_kpts_2dbz)
!   3) gerar a malha Monkhorst-Pack 2D dobrada na 1a ZB (gen_kpts_2dbz)
!
! Todo o codigo usa precisao simples (real padrao).
!
! Convencoes:
!   - rlat(i,:) e o i-esimo vetor da rede real    (ex.: em Angstrom)
!   - blat(i,:) e o i-esimo vetor da rede reciproca (ex.: em 1/Angstrom)
!     com a_i . b_j = 2*pi*delta_ij
!   - O material 2D esta no plano xy: a1 e a2 no plano, a3 fora do plano
!     (direcao do vacuo). A ZB 2D e construida com as componentes x,y de
!     b1 e b2, e kz = 0 sempre.
!
! Definicao de kden (mesma do WanTiBEXOS, flag RK com MESH_TYPE= RK2D,
! User_Manual secao 3.7, eq. 64):
!   NGX = int( max(1, kden*|b1|/(2*pi) + 0.5) )
!   NGY = int( max(1, kden*|b2|/(2*pi) + 0.5) )
!   NGZ = 1
! Malha Monkhorst-Pack sem shift (eq. 63):
!   k = n1/NGX * b1 + n2/NGY * b2,   n1 = 0..NGX-1, n2 = 0..NGY-1
! Cada ponto e transladado por um vetor G = m1*b1 + m2*b2 para dentro da
! 1a ZB (celula de Wigner-Seitz da rede reciproca 2D). Pontos que caem na
! borda da ZB sao escritos com TODAS as suas copias equivalentes na borda
! (ex.: um vertice K do hexagono aparece 3 vezes), de modo que a ZB 2D fica
! completa e fechada. Portanto:
!   nkpt = NGX*NGY + (numero de copias extras na borda)
!===============================================================================
module bz2d_mod
  implicit none
  private

  public :: rec_lattice, count_kpts_2dbz, gen_kpts_2dbz

  ! numero maximo de copias equivalentes de um ponto na borda da ZB
  integer, parameter :: maximg = 8

  ! tolerancia relativa (a |b|^2) para decidir se um ponto esta na borda
  real, parameter :: tol_bz = 1.0e-5

contains

  !-----------------------------------------------------------------------------
  ! Vetores da rede reciproca:
  !   b1 = 2pi (a2 x a3)/V,  b2 = 2pi (a3 x a1)/V,  b3 = 2pi (a1 x a2)/V
  !   V  = a1 . (a2 x a3)
  !-----------------------------------------------------------------------------
  subroutine rec_lattice(rlat, blat)
    real, dimension(3,3), intent(in)  :: rlat
    real, dimension(3,3), intent(out) :: blat

    real, dimension(3) :: a1, a2, a3
    real :: vol, twopi

    twopi = 8.0 * atan(1.0)

    a1 = rlat(1,:)
    a2 = rlat(2,:)
    a3 = rlat(3,:)

    vol = dot_product(a1, cross(a2, a3))

    if (abs(vol) < 1.0e-6) then
      write(*,*) 'ERRO (rec_lattice): volume da celula ~ 0. Vetores colineares/coplanares?'
      stop 1
    end if

    blat(1,:) = twopi * cross(a2, a3) / vol
    blat(2,:) = twopi * cross(a3, a1) / vol
    blat(3,:) = twopi * cross(a1, a2) / vol
  end subroutine rec_lattice

  !-----------------------------------------------------------------------------
  ! Numero de pontos k da ZB 2D completa:
  !   NGX*NGY pontos da malha + copias equivalentes dos pontos de borda
  !-----------------------------------------------------------------------------
  subroutine count_kpts_2dbz(blat, kden, nkpt)
    real, dimension(3,3), intent(in)  :: blat
    real,                 intent(in)  :: kden
    integer,              intent(out) :: nkpt

    real, dimension(2) :: b1, b2, k
    real, dimension(2,maximg) :: kimg
    integer :: ngx, ngy, n1, n2, nimg

    call mesh_size(blat, kden, ngx, ngy)
    b1 = blat(1,1:2)
    b2 = blat(2,1:2)

    nkpt = 0
    do n2 = 0, ngy - 1
      do n1 = 0, ngx - 1
        k = (real(n1)/real(ngx)) * b1 + (real(n2)/real(ngy)) * b2
        call bz_images(k, b1, b2, nimg, kimg)
        nkpt = nkpt + nimg
      end do
    end do
  end subroutine count_kpts_2dbz

  !-----------------------------------------------------------------------------
  ! Gera a malha Monkhorst-Pack 2D levada para a 1a ZB, incluindo todas as
  ! copias equivalentes na borda. Coordenadas cartesianas, kpt(:,3) = 0.
  ! Usa exatamente o mesmo laco de count_kpts_2dbz.
  !-----------------------------------------------------------------------------
  subroutine gen_kpts_2dbz(blat, kden, nkpt, kpt)
    real, dimension(3,3),    intent(in)  :: blat
    real,                    intent(in)  :: kden
    integer,                 intent(in)  :: nkpt
    real, dimension(nkpt,3), intent(out) :: kpt

    real, dimension(2) :: b1, b2, k
    real, dimension(2,maximg) :: kimg
    integer :: ngx, ngy, n1, n2, nimg, im, ik

    call mesh_size(blat, kden, ngx, ngy)
    b1 = blat(1,1:2)
    b2 = blat(2,1:2)

    ik = 0
    do n2 = 0, ngy - 1
      do n1 = 0, ngx - 1
        k = (real(n1)/real(ngx)) * b1 + (real(n2)/real(ngy)) * b2
        call bz_images(k, b1, b2, nimg, kimg)
        do im = 1, nimg
          ik = ik + 1
          if (ik > nkpt) then
            write(*,*) 'ERRO (gen_kpts_2dbz): mais pontos que nkpt =', nkpt
            stop 1
          end if
          kpt(ik,1) = kimg(1,im)
          kpt(ik,2) = kimg(2,im)
          kpt(ik,3) = 0.0
        end do
      end do
    end do

    if (ik /= nkpt) then
      write(*,*) 'ERRO (gen_kpts_2dbz): gerados', ik, 'pontos, esperado nkpt =', nkpt
      stop 1
    end if
  end subroutine gen_kpts_2dbz

  !=============================================================================
  ! Rotinas auxiliares (privadas)
  !=============================================================================

  !-----------------------------------------------------------------------------
  ! Tamanho da malha (WanTiBEXOS, eq. 64, MESH_TYPE= RK2D)
  !-----------------------------------------------------------------------------
  subroutine mesh_size(blat, kden, ngx, ngy)
    real, dimension(3,3), intent(in)  :: blat
    real,                 intent(in)  :: kden
    integer,              intent(out) :: ngx, ngy

    real :: twopi, nb1, nb2

    if (kden <= 0.0) then
      write(*,*) 'ERRO: kden deve ser > 0. kden =', kden
      stop 1
    end if

    twopi = 8.0 * atan(1.0)
    nb1 = sqrt(dot_product(blat(1,:), blat(1,:)))
    nb2 = sqrt(dot_product(blat(2,:), blat(2,:)))

    ngx = int(max(1.0, kden*nb1/twopi + 0.5))
    ngy = int(max(1.0, kden*nb2/twopi + 0.5))
  end subroutine mesh_size

  !-----------------------------------------------------------------------------
  ! Retorna todas as imagens k - G que estao na 1a ZB (celula de
  ! Wigner-Seitz). Ponto interior: nimg = 1. Ponto na aresta: nimg = 2.
  ! Vertice (ex.: K do hexagono): nimg = 3 (ou 4 numa rede retangular).
  !-----------------------------------------------------------------------------
  subroutine bz_images(k, b1, b2, nimg, kimg)
    real, dimension(2),        intent(in)  :: k, b1, b2
    integer,                   intent(out) :: nimg
    real, dimension(2,maximg), intent(out) :: kimg

    real, dimension(2) :: g, d
    real    :: dmin, d2, tol, n1, n2
    integer :: m1, m2, nshell

    tol = tol_bz * (dot_product(b1,b1) + dot_product(b2,b2))

    ! vizinhos G = m1*b1 + m2*b2 (|m1|,|m2| <= nshell) que bastam para qualquer rede, mesmo com b1 e b2 quase paralelos:
    ! a imagem d na ZB tem |d| <= (|b1|+|b2|)/2, e a componente dela em b1 ou b2 e no maximo |d| max(|b1|,|b2|)/|b1 x b2|
    n1 = sqrt(dot_product(b1, b1))
    n2 = sqrt(dot_product(b2, b2))
    nshell = 1 + ceiling(max(n1, n2) * 0.5*(n1 + n2) / abs(b1(1)*b2(2) - b1(2)*b2(1)))

    ! 1) menor distancia de k a um ponto G da rede reciproca
    dmin = huge(1.0)
    do m2 = -nshell, nshell
      do m1 = -nshell, nshell
        g  = real(m1) * b1 + real(m2) * b2
        d  = k - g
        dmin = min(dmin, dot_product(d, d))
      end do
    end do

    ! 2) todas as imagens k - G com essa distancia minima
    nimg = 0
    kimg = 0.0
    do m2 = -nshell, nshell
      do m1 = -nshell, nshell
        g  = real(m1) * b1 + real(m2) * b2
        d  = k - g
        d2 = dot_product(d, d)
        if (d2 <= dmin + tol) then
          nimg = nimg + 1
          if (nimg > maximg) then
            write(*,*) 'ERRO (bz_images): numero de imagens > maximg'
            stop 1
          end if
          kimg(:,nimg) = d
        end if
      end do
    end do
  end subroutine bz_images

  !-----------------------------------------------------------------------------
  ! Produto vetorial
  !-----------------------------------------------------------------------------
  function cross(a, b) result(c)
    real, dimension(3), intent(in) :: a, b
    real, dimension(3) :: c

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
  end function cross

end module bz2d_mod
