   subroutine pm32_order(nzero,np,layer,perm,edge)
      implicit none
      integer(8),intent(in) :: nzero
      integer,intent(in) :: np,layer
      integer,intent(out) :: perm(np),edge(np)
      integer key(np),parent_end(0:63),child_end(0:7),group_end(0:511)
      integer l,bx,by,bz,parent,child,drop,src

      if (np==0) return
      ! ZIPX I2, ratio_cs=4。原编码的第 15:14 位给出 PM2 父格，第 13 位给出 PM32 子格。
      !$omp simd private(bx,by,bz,parent,child)
      do l=1,np
         bx=ibits(int(xp(1,nzero+l),4),13,3)
         by=ibits(int(xp(2,nzero+l),4),13,3)
         bz=ibits(int(xp(3,nzero+l),4),13,3)
         parent=shiftr(bx,1)+4*shiftr(by,1)+16*shiftr(bz,1)
         child=iand(bx,1)+2*iand(by,1)+4*iand(bz,1)
         key(l)=8*parent+child
      enddo

      ! 两趟稳定计数排序，先低位再高位。只重排粗格内下标，重复桶的计数保持串行。
      child_end=0
      parent_end=0
      do l=1,np
         child=iand(key(l),7)
         parent=shiftr(key(l),3)
         child_end(child)=child_end(child)+1
         parent_end(parent)=parent_end(parent)+1
      enddo
      do l=1,7
         child_end(l)=child_end(l)+child_end(l-1)
      enddo
      do l=1,63
         parent_end(l)=parent_end(l)+parent_end(l-1)
      enddo
      do l=np,1,-1
         child=iand(key(l),7)
         edge(child_end(child))=l
         child_end(child)=child_end(child)-1
      enddo
      do l=np,1,-1
         src=edge(l)
         parent=shiftr(key(src),3)
         perm(parent_end(parent))=src
         parent_end(parent)=parent_end(parent)-1
      enddo

      ! 每个位置返回所属段的末下标。比 PM32 更细的网格仍由调用方核对实际中心。
      drop=merge(3,0,layer==2)
      !$omp simd
      do l=1,np
         edge(l)=shiftr(key(perm(l)),drop)
      enddo
      ! 排序后每个有效键只有一个段末，各段写入不同槽位，再按键并行回填。
      !$omp simd
      do l=1,np-1
         if (edge(l)/=edge(l+1)) group_end(edge(l))=l
      enddo
      group_end(edge(np))=np
      !$omp simd
      do l=1,np
         edge(l)=group_end(edge(l))
      enddo
   end subroutine pm32_order
