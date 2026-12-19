module m_geomap

    !! Geographical coordinate <-> Cartesian Coordinate
    !!
    !! Copyright 2013-2026 Takuto Maeda. All rights reserved. This project is released under the MIT license.

    use m_std
    use m_gk
    implicit none

    save
    private

    public :: geomap__g2c
    public :: geomap__c2g

contains

    subroutine geomap__g2c(lon, lat, lon0, lat0, phi, x, y, gamma)
        
        !! Geomap change from geographical (lat,lon) to cartesian (x,y) with rotation

        real(SP), intent(in)  :: lon
        real(SP), intent(in)  :: lat
        real(SP), intent(in)  :: lon0 !! center longitude
        real(SP), intent(in)  :: lat0 !! center latitude
        real(SP), intent(in)  :: phi  !! clockwise azimuth (deg.). for phi=0, x:north and y:east
        real(SP), intent(out) :: x
        real(SP), intent(out) :: y
        real(SP), intent(out), optional :: gamma

        real(SP) :: xx, yy
        real(SP) :: phi_r


        phi_r = std__deg2rad(phi)
        if(present(gamma)) then
            call gk__lltoxy(lon, lat, lon0, lat0, xx, yy, gamma)
        else
            call gk__lltoxy(lon, lat, lon0, lat0, xx, yy)
        end if

        x = cos(phi_r) * xx + sin(phi_r) * yy
        y = -sin(phi_r) * xx + cos(phi_r) * yy

    end subroutine geomap__g2c

    
    subroutine geomap__c2g(x, y, lon0, lat0, phi, lon, lat, gamma)

        !! Geomap change from geographical (lat,lon) to cartesian (x,y) with rotation

        real(SP), intent(in) :: x
        real(SP), intent(in) :: y
        real(SP), intent(in)  :: lon0 !! center longitude
        real(SP), intent(in)  :: lat0 !! center latitude
        real(SP), intent(in)  :: phi !! clockwise azimuth (deg.). for phi=0, x:north and y:east
        real(SP), intent(out)  :: lon
        real(SP), intent(out)  :: lat
        real(SP), intent(out), optional :: gamma

        real(SP) :: xx, yy
        real(SP) :: phi_r

        phi_r = std__deg2rad(phi)
        xx = cos(phi_r) * x - sin(phi_r) * y
        yy = sin(phi_r) * x + cos(phi_r) * y

        if(present(gamma)) then
            call gk__xytoll(xx, yy, lon0, lat0, lon, lat, gamma)
        else
            call gk__xytoll(xx, yy, lon0, lat0, lon, lat)
        end if

    end subroutine geomap__c2g

end module m_geomap
