// Avisynth v2.5.  Copyright 2002 Ben Rudiak-Gould et al.
// http://www.avisynth.org

// This program is free software; you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation; either version 2 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program; if not, write to the Free Software
// Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA, or visit
// http://www.gnu.org/copyleft/gpl.html .
//
// Linking Avisynth statically or dynamically with other modules is making a
// combined work based on Avisynth.  Thus, the terms and conditions of the GNU
// General Public License cover the whole combination.
//
// As a special exception, the copyright holders of Avisynth give you
// permission to link Avisynth with independent modules that communicate with
// Avisynth solely through the interfaces defined in avisynth.h, regardless of the license
// terms of these independent modules, and to copy and distribute the
// resulting combined work under terms of your choice, provided that
// every copy of the combined work is accompanied by a complete copy of
// the source code of Avisynth (the version of Avisynth used to produce the
// combined work), being distributed under the terms of the GNU General
// Public License plus this exception.  An independent module is a module
// which is not derived from or based on Avisynth, such as 3rd-party filters,
// import and export plugins, or graphical user interfaces.

#include "./avs/minmax.h"
#include "./resample.h"

#define myfree(ptr) if (ptr!=nullptr) { free(ptr); ptr=nullptr;}
#define mydelete(ptr) if (ptr!=nullptr) { delete ptr; ptr=nullptr;}
#define mydelete2(ptr) if (ptr!=nullptr) { delete[] ptr; ptr=nullptr;}

#include <type_traits>

#include "./resample_sse.h"

#define JPSDR_RESTRICT __restrict

// VS 2013
#if _MSC_VER >= 1800
#define AVX2_BUILD_POSSIBLE
#endif

// VS 2017 v15.3
#if _MSC_VER >= 1911
  #define AVX512_BUILD_POSSIBLE
#endif

// VS 2019
#if (_MSC_VER >= 1922) || defined(__clang__)
  #define JPSDR_CONSTEXPR constexpr
#else
  #define JPSDR_CONSTEXPR
#endif

#include "./float16.h"
#include "./convert_float16.h"

#ifdef AVX2_BUILD_POSSIBLE
#include "./resample_avx2.h"
#include "./convert_float16_avx2.h"
#endif

#ifdef AVX512_BUILD_POSSIBLE
#include "./resample_avx512.h"
#include "./convert_float16_avx512.h"
#endif

extern ThreadPoolInterface *poolInterface;

static bool is_paramstring_empty_or_auto(const char* param)
{
	if (param==nullptr) return true;
	return (_stricmp(param,"auto")==0); // true is match
}

static bool getChromaLocation(const char* chromaloc_name, IScriptEnvironment* env, ChromaLocation_e& _ChromaLocation)
{
	ChromaLocation_e index=AVS_CHROMA_UNUSED;

	if (_stricmp(chromaloc_name,"left")==0) index=AVS_CHROMA_LEFT;
	if (_stricmp(chromaloc_name,"center")==0) index=AVS_CHROMA_CENTER;
	if ((_stricmp(chromaloc_name,"top_left")==0) || 
		(_stricmp(chromaloc_name,"topleft")==0)) index=AVS_CHROMA_TOP_LEFT;
	if (_stricmp(chromaloc_name,"top")==0) index=AVS_CHROMA_TOP; // not used in Avisynth
	if ((_stricmp(chromaloc_name,"bottom_left")==0) ||
		(_stricmp(chromaloc_name,"bottomleft")==0)) index=AVS_CHROMA_BOTTOM_LEFT; // not used in Avisynth
	if (_stricmp(chromaloc_name,"bottom")==0) index=AVS_CHROMA_BOTTOM; // not used in Avisynth
	if (_stricmp(chromaloc_name,"dv")==0) index=AVS_CHROMA_DV; // Special to Avisynth
	// compatibility
	if (_stricmp(chromaloc_name,"mpeg1")==0) index=AVS_CHROMA_CENTER;
	if (_stricmp(chromaloc_name,"mpeg2")==0) index=AVS_CHROMA_LEFT;
	if (_stricmp(chromaloc_name,"jpeg")==0) index=AVS_CHROMA_CENTER;

	if (index!=AVS_CHROMA_UNUSED)
	{
		_ChromaLocation = index;
		return true;
	}

	env->ThrowError("Unknown chroma placement");
	// empty
	return false;
}

static void chromaloc_parse_merge_with_props(const VideoInfo& vi, const char* chromaloc_name, const AVSMap* props, ChromaLocation_e& _ChromaLocation, ChromaLocation_e _ChromaLocation_Default, IScriptEnvironment* env)
{
	if (props!=nullptr)
	{
		if (vi.Is420() || vi.Is422() || vi.IsYV411())
		{ // yes, YV411 can also have valid _ChromaLocation, if 'left'-ish one is given
			if (env->propNumElements(props,"_ChromaLocation")>0)
				_ChromaLocation_Default = (ChromaLocation_e)env->propGetIntSaturated(props,"_ChromaLocation",0,nullptr);
		}
		else
		{
			// Theoretically RGB and not subsampled formats must not have chroma location
			if (env->propNumElements(props,"_ChromaLocation")>0)
			{
				// Uncommented for a while, just ignore when there is any
				// env->ThrowError("Error: _ChromaLocation property found at a non-subsampled source.");
			}
		}
	}

	if (is_paramstring_empty_or_auto(chromaloc_name) || !getChromaLocation(chromaloc_name, env, _ChromaLocation))
		_ChromaLocation = _ChromaLocation_Default;
}

AVS_FORCEINLINE static float pos_GCSO(int where, int s)
{
	return (where==SITE_START) ? 0.0f : (where==SITE_CENTER) ? (s-1)*0.5f : (float)(s-1);
}

bool GetChromaSitingOffsets(int chromaloc, bool planeV, int xs, int ys, ChromaSitingOffsets& o)
{
	int h, v;
	// get per-axis siting for the chromaloc, then convert to offsets
	switch (chromaloc)
	{
		case AVS_CHROMA_LEFT :
			h=SITE_START;
			v=SITE_CENTER;
			break;
		case AVS_CHROMA_CENTER :
			h=SITE_CENTER;
			v=SITE_CENTER;
			break;
		case AVS_CHROMA_TOP_LEFT :
			h=SITE_START;
			v=SITE_START;
			break;
		case AVS_CHROMA_TOP :
			h=SITE_CENTER;
			v=SITE_START;
			break;
		case AVS_CHROMA_BOTTOM_LEFT :
			h=SITE_START;
			v=SITE_END;
			break;
		case AVS_CHROMA_BOTTOM :
			h=SITE_CENTER;
			v=SITE_END;
			break;
		case AVS_CHROMA_DV :
			h=SITE_START;
			v=(planeV) ? SITE_START : SITE_END;
			break;
		default: return false;
	}
	// xs and ys are the subsampling divisor: 1 (no ss), 2 or 4.
	o.x = pos_GCSO(h, xs);
	o.y = pos_GCSO(v, ys);
	if ((ys==2) && (chromaloc!=AVS_CHROMA_DV))
	{
		// Interlaced vertical 2x subsampling: in a 4-row frame group, top-field chroma sits at frame
		// row y (between field rows 0 and 1), bottom-field chroma at frame row 2+y (between field
		// rows 0 and 1 of the bottom field, which starts at frame row 1).
		// E.g. mpeg2: 0.25 and 0.75.
		o.ty = o.y * 0.5f;
		o.by = o.y * 0.5f + 0.5f;
	}
	else
	{
		// ys == 1: no vertical subsampling, 0.
		// ys == 4 (4:1:0): a 4-row chroma group can't be split to a single offset per field;
		//       left flat (no known use case either)
		o.ty = o.by = o.y;
	}
	return true;
}

/*
Chroma sampling point position of a subsampled chroma plane for the resizers:
relative to the frame top/left border, in the plane coordinates. For reference,
the border of the frame is at 0.5 units of luma from the first luma sampling point,
i.e. the luma sampling point is at the pixel's center.
The siting itself is the per-axis definition shared with ConvertToYUV4xx, see
GetChromaSitingOffsets (in luma units from the first luma sample of the xs*ys block).
AVS_CHROMA_UNUSED (no placement given, no _ChromaLocation) or an unknown value: centered.
That is how the resizers worked before 3.7.4 (each chroma plane resized around its own pixel
centers); kept so that clips without chroma placement info (no placement parameter, no
_ChromaLocation frame property) give the same result as before.
Only "dv" differs between U and V (vertically).
*/
static void GetResizerChromaPosition(double& cp_h, double& cp_v, int chroma_placement, bool planeV, int ss_h, int ss_v)
{
  const int xs = 1 << ss_h;
  const int ys = 1 << ss_v;
  ChromaSitingOffsets o;
  if (!GetChromaSitingOffsets(chroma_placement, planeV, xs, ys, o))
  {
    cp_h = 0.5;
    cp_v = 0.5;
    return;
  }
  cp_h = (o.x + 0.5) / xs;
  cp_v = (o.y + 0.5) / ys;
}

// returns the requested horizontal or vertical pixel center position
// planeV: chroma position for the V plane instead of U (differs only vertically, for "dv")
static void GetCenterShiftForResizers(double& center_pos_luma, double& center_pos_chroma, bool preserve_center, int chroma_placement, VideoInfo &vi, bool for_horizontal, bool planeV = false)
{
  double center_pos_h_luma = 0.0;
  double center_pos_v_luma = 0.0;
  // if not needed, these won't be used
  double center_pos_h_chroma = 0.0;
  double center_pos_v_chroma = 0.0;

  // chroma, only if applicable (YA NumComponents()==2)
  if (vi.IsPlanar() && (vi.NumComponents()>1) && !vi.IsRGB() && !vi.IsYA())
  {
    double cp_s_h = 0;
    double cp_s_v = 0;

    if (preserve_center)
	{
      // same for source and destination
      const int src_ss_h = vi.GetPlaneWidthSubsampling(PLANAR_U);
      const int src_ss_v = vi.GetPlaneHeightSubsampling(PLANAR_U);
      GetResizerChromaPosition(cp_s_h, cp_s_v, chroma_placement, planeV, src_ss_h, src_ss_v);
    }

    center_pos_h_chroma = cp_s_h;
    center_pos_v_chroma = cp_s_v;
  }

  // luma/rgb planes
  if (preserve_center)
  {
    center_pos_h_luma = 0.5;
    center_pos_v_luma = 0.5;
  }
  else
  {
    center_pos_h_luma = 0.0;
    center_pos_v_luma = 0.0;
  }

  // fill return ref values
  if (for_horizontal)
  {
    center_pos_luma = center_pos_h_luma;
    center_pos_chroma = center_pos_h_chroma;
  }
  else
  {
    // vertical
    center_pos_luma = center_pos_v_luma;
    center_pos_chroma = center_pos_v_chroma;
  }
}


/***************************************
 ***** Vertical Resizer Assembly *******
 ***************************************/

template<typename pixel_t>
static void resize_v_planar_pointresize(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int bits_per_pixel, int MinY, int MaxY, const uint8_t range,const bool mode_YUY2)
{
  pixel_t *src0 = (pixel_t *)src8;
  pixel_t *dst0 = (pixel_t *)dst8;
  src_pitch/=sizeof(pixel_t);
  dst_pitch/=sizeof(pixel_t);

  for (int y = MinY; y < MaxY; y++)
  {
	const pixel_t *src_ptr = src0 + src_pitch*program->pixel_offset[y];
    
	memcpy(dst0,src_ptr,width*sizeof(pixel_t));

    dst0+=dst_pitch;
  }
}


static void resize_v_c_planar_u8(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int bits_per_pixel, int MinY, int MaxY, const uint8_t range,const bool mode_YUY2)
{
  const int filter_size = program->filter_size;
  const int kernel_size = program->filter_size_real;

  const short* JPSDR_RESTRICT current_coeff = program->pixel_coefficient+filter_size*MinY;

  const BYTE *src = src8;
  BYTE *dst = dst8;
  
  const int src_pitch1 = src_pitch;
  const int dst_pitch1 = dst_pitch;
  
  const int src_pitch2 = src_pitch1 << 1;
  const int src_pitch3 = 3*src_pitch1;
  const int src_pitch4 = src_pitch1 << 2;

  // perhaps helps vectorizing decision
  const int ksmod4 = (kernel_size >> 2) << 2;

  const int rounder = 1 << (FPScale8bits - 1); // rounder;

  const int val_min = (range==1) ? 0 : 16;
  const int val_max = ((range==1) || (range==4)) ? 255 : (range==2) ? 235 : 240;

  if ((mode_YUY2) && ((range>=2) && (range<=3)))
  {
	const int TabMax[4] = {235,240,235,240};

    for (int y = MinY; y < MaxY; y++)
    {
      const BYTE *src_ptr = src + src_pitch1*program->pixel_offset[y];

      for (int x = 0; x < width; x++)
	  {
        const BYTE* JPSDR_RESTRICT src2_ptr = src_ptr + x;
		
        int resultx4[4] = {rounder,0,0,0};
		
        for (int i = 0; i < ksmod4; i += 4)
	    {
		  resultx4[0] += ((short)*(src2_ptr))*current_coeff[i];
		  resultx4[1] += ((short)*(src2_ptr+src_pitch1))*current_coeff[i+1];
		  resultx4[2] += ((short)*(src2_ptr+src_pitch2))*current_coeff[i+2];
		  resultx4[3] += ((short)*(src2_ptr+src_pitch3))*current_coeff[i+3];
		  src2_ptr += src_pitch4;
        }
		
		int result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
		
        for (int i = ksmod4; i < kernel_size; i++)
	    {
	      result_single += ((short)*(src2_ptr))*current_coeff[i];
		  src2_ptr += src_pitch1;
        }
        result_single = result_single >> FPScale8bits;
		result_single = (result_single>TabMax[x & 0x03]) ? TabMax[x & 0x3] : (result_single<16) ? 16 : result_single;
		dst[x] = (BYTE) result_single;
      }

      dst += dst_pitch1;
      current_coeff += filter_size;
    }
  }
  else
  {
    for (int y = MinY; y < MaxY; y++)
    {
      const BYTE *src_ptr = src + src_pitch1*program->pixel_offset[y];

      for (int x = 0; x < width; x++)
	  {
        const BYTE* JPSDR_RESTRICT src2_ptr = src_ptr + x;
		
        int resultx4[4] = {rounder,0,0,0};
		
        for (int i = 0; i < ksmod4; i += 4)
	    {
		  resultx4[0] += ((short)*(src2_ptr))*current_coeff[i];
		  resultx4[1] += ((short)*(src2_ptr+src_pitch1))*current_coeff[i+1];
		  resultx4[2] += ((short)*(src2_ptr+src_pitch2))*current_coeff[i+2];
		  resultx4[3] += ((short)*(src2_ptr+src_pitch3))*current_coeff[i+3];
		  src2_ptr += src_pitch4;
        }
		
		int result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
		
        for (int i = ksmod4; i < kernel_size; i++)
	    {
	      result_single += ((short)*(src2_ptr))*current_coeff[i];
		  src2_ptr += src_pitch1;
        }
        result_single = result_single >> FPScale8bits;
		result_single = (result_single>val_max) ? val_max : (result_single<val_min) ? val_min : result_single;
		dst[x] = (BYTE) result_single;
      }

      dst += dst_pitch1;
      current_coeff += filter_size;
    }
  }
}


template<bool lessthan16bit>
static void resize_v_c_planar_u16(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int bits_per_pixel, int MinY, int MaxY, const uint8_t range,const bool mode_YUY2)
{
  const int filter_size = program->filter_size;
  const int kernel_size = program->filter_size_real;

  const short* JPSDR_RESTRICT current_coeff = program->pixel_coefficient+filter_size*MinY;

  const uint16_t *src = (uint16_t *)src8;
  uint16_t *dst = (uint16_t *)dst8;
  
  const int src_pitch1 = src_pitch >> 1;
  const int dst_pitch1 = dst_pitch >> 1;
  
  const int src_pitch2 = src_pitch1 << 1;
  const int src_pitch3 = 3*src_pitch1;
  const int src_pitch4 = src_pitch1 << 2;

  // perhaps helps vectorizing decision
  const int ksmod4 = (kernel_size >> 2) << 2;

  const int val_min = (range==1) ? 0 : (int)16 << (bits_per_pixel-8);
  const int val_max = ((range==1) || (range==4)) ? ((int)1 << bits_per_pixel)-1 : (range==2) ?
		(int)235 << (bits_per_pixel-8) : (int)240 << (bits_per_pixel-8);

  const int rounder = 1 << (FPScale16bits - 1); // rounder;

  // for 16 bits only
  const short shifttosigned_short = -32768;
  const int shiftfromsigned_int = 32768 << FPScale16bits;

  for (int y = MinY; y < MaxY; y++)
  {
    const uint16_t *src_ptr = src + src_pitch1*program->pixel_offset[y];

    for (int x = 0; x < width; x++)
	{

      // theoretically, no need for int64 accumulator,
      // sum of coeffs is 1.0 that is (1 << FPScale16bits) in integer arithmetic
      const uint16_t* JPSDR_RESTRICT src2_ptr = src_ptr + x;
	  int result_single,resultx4[4] = {rounder,0,0,0};
		
	  if JPSDR_CONSTEXPR (!lessthan16bit)
	  {
		for (int i = 0; i < ksmod4; i+=4)
		{
		  resultx4[0] += ((short)(*(src2_ptr) + shifttosigned_short))*current_coeff[i];
		  resultx4[1] += ((short)(*(src2_ptr+src_pitch1) + shifttosigned_short))*current_coeff[i+1];
		  resultx4[2] += ((short)(*(src2_ptr+src_pitch2) + shifttosigned_short))*current_coeff[i+2];
		  resultx4[3] += ((short)(*(src2_ptr+src_pitch3) + shifttosigned_short))*current_coeff[i+3];
		  src2_ptr += src_pitch4;
		}
		
		result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
		
		for (int i = ksmod4; i < kernel_size; i++)
		{
		  result_single +=((short)(*(src2_ptr) + shifttosigned_short))*current_coeff[i];
		  src2_ptr += src_pitch1;
		}
		result_single += shiftfromsigned_int;
	  }
	  else
	  {
		for (int i = 0; i < ksmod4; i+=4)
		{
		  resultx4[0] += ((short)*(src2_ptr))*current_coeff[i];
		  resultx4[1] += ((short)*(src2_ptr+src_pitch1))*current_coeff[i+1];
		  resultx4[2] += ((short)*(src2_ptr+src_pitch2))*current_coeff[i+2];
		  resultx4[3] += ((short)*(src2_ptr+src_pitch3))*current_coeff[i+3];
		  src2_ptr += src_pitch4;
		}
		
		result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
		
		for (int i = ksmod4; i < kernel_size; i++)
		{
		  result_single += ((short)*(src2_ptr))*current_coeff[i];
		  src2_ptr += src_pitch1;
		}
	  }

      result_single = result_single >> FPScale16bits;
	  result_single = (result_single>val_max) ? val_max : (result_single<val_min) ? val_min : result_single;
      dst[x] = (uint16_t)result_single;
    }

    dst += dst_pitch1;
    current_coeff += filter_size;
  }
}


static void resize_v_c_planar_f(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int bits_per_pixel, int MinY, int MaxY, const uint8_t range,const bool mode_YUY2)
{
  const int filter_size = program->filter_size;
  const int kernel_size = program->filter_size_real;

  const float* JPSDR_RESTRICT current_coeff = program->pixel_coefficient_float+filter_size*MinY;

  const float *src = (float *)src8;
  float *dst = (float *)dst8;
  const int src_pitch1 = src_pitch >> 2;
  const int dst_pitch1 = dst_pitch >> 2;
  
  const int src_pitch2 = src_pitch1 << 1;
  const int src_pitch3 = 3*src_pitch1;
  const int src_pitch4 = src_pitch1 << 2;

  // perhaps helps vectorizing decision
  const int ksmod4 = (kernel_size >> 2) << 2;

  for (int y = MinY; y < MaxY; y++)
  {
    const float *src_ptr = src + src_pitch1*program->pixel_offset[y];

    for (int x = 0; x < width; x++)
	{
      const float* JPSDR_RESTRICT src2_ptr = src_ptr + x;
	  float resultx4[4]={0.0,0.0,0.0,0.0};
		
      for (int i = 0; i < ksmod4; i += 4)
	  {
        resultx4[0] += (*(src2_ptr))*current_coeff[i];
        resultx4[1] += (*(src2_ptr+src_pitch1))*current_coeff[i+1];
        resultx4[2] += (*(src2_ptr+src_pitch2))*current_coeff[i+2];
        resultx4[3] += (*(src2_ptr+src_pitch3))*current_coeff[i+3];
        src2_ptr += src_pitch4;
      }
	  
	  float result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
	  
      for (int i = ksmod4; i < kernel_size; i++)
	  {
        result_single += (*src2_ptr)*current_coeff[i];
        src2_ptr += src_pitch1;
      }
      dst[x] = result_single;
    }

    dst += dst_pitch1;
    current_coeff += filter_size;
  }
}


// Point resize (filter_size 1) between 16 bit float and 32 bit float: a row copy with the exact widening or the
// rounding of ConvertBits (16 bit float to 16 bit float is resize_v_planar_pointresize<uint16_t>).
template<bool half_in>
static void resize_v_planar_pointresize_float16(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int bits_per_pixel, int MinY, int MaxY, const uint8_t range,const bool mode_YUY2)
{
	AVS_UNUSED(bits_per_pixel);
	AVS_UNUSED(range);
	AVS_UNUSED(mode_YUY2);

	for (int y=MinY; y<MaxY; y++)
	{
		const BYTE *s=src8+(size_t)src_pitch*program->pixel_offset[y];

		if JPSDR_CONSTEXPR (half_in)
		{
			convert_half_to_float_row_c(reinterpret_cast<const uint16_t*>(s), reinterpret_cast<float*>(dst8), width);
		}
		else
		{
			convert_float_to_half_row_c(reinterpret_cast<const float*>(s), reinterpret_cast<uint16_t*>(dst8), width);
		}
		dst8 += dst_pitch;
	}
}


/***************************************
 ********* Horizontal Resizer** ********
 ***************************************/


static void resize_h_c_planar_u8(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int height, int bits_per_pixel,const uint8_t range,const bool mode_YUY2)
{
	int filter_size = program->filter_size;

	const BYTE *src_ptr = src8;
	BYTE *dst_ptr = dst8;
  
	const int src_pitch1 = src_pitch;
	const int dst_pitch1 = dst_pitch;

	const int val_min = (range==1) ? 0 : 16;
	const int val_max = ((range==1) || (range==4)) ? 255 : (range==2) ? 235 : 240;

	// perhaps helps vectorizing decision
	const int kernel_size = program->filter_size_real;
	const int ksmod4 = (kernel_size >> 2) << 2;
	const int ksmod8 = (kernel_size >> 3) << 3;
	
	const int rounder = 1 << (FPScale8bits - 1); // rounder;

	if ((mode_YUY2) && ((range>=2) && (range<=3)))
	{
		const int TabMax[4] = {235,240,235,240};

		// external loop y is much faster
		for (int y = 0; y < height; y++)  
		{
			const short* JPSDR_RESTRICT current_coeff = program->pixel_coefficient;
			BYTE* JPSDR_RESTRICT dst2_ptr = dst_ptr;

			for (int x = 0; x < width; x++)
			{
				const BYTE* JPSDR_RESTRICT src2_ptr = src_ptr + program->pixel_offset[x];
				int resultx8[8] = {rounder,0,0,0,0,0,0,0},resultx4[4] = {0,0,0,0};
				
				for (int i = 0; i < ksmod8; i += 8)
				{
					resultx8[0] += ((short)src2_ptr[i])*current_coeff[i];
					resultx8[1] += ((short)src2_ptr[i+1])*current_coeff[i+1];
					resultx8[2] += ((short)src2_ptr[i+2])*current_coeff[i+2];
					resultx8[3] += ((short)src2_ptr[i+3])*current_coeff[i+3];
					resultx8[4] += ((short)src2_ptr[i+4])*current_coeff[i+4];
					resultx8[5] += ((short)src2_ptr[i+5])*current_coeff[i+5];
					resultx8[6] += ((short)src2_ptr[i+6])*current_coeff[i+6];
					resultx8[7] += ((short)src2_ptr[i+7])*current_coeff[i+7];
				}
				
				int result_singlex8 = resultx8[0]+resultx8[1]+resultx8[2]+resultx8[3]+resultx8[4]
					+resultx8[5]+resultx8[6]+resultx8[7];

				for (int i = ksmod8; i < ksmod4; i += 4)
				{
					resultx4[0] += ((short)src2_ptr[i])*current_coeff[i];
					resultx4[1] += ((short)src2_ptr[i+1])*current_coeff[i+1];
					resultx4[2] += ((short)src2_ptr[i+2])*current_coeff[i+2];
					resultx4[3] += ((short)src2_ptr[i+3])*current_coeff[i+3];
				}
				
				int result_singlex4 = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
				int result_single = result_singlex8 + result_singlex4;
				
				for (int i = ksmod4; i < kernel_size; i++)
					result_single += ((short)src2_ptr[i])*current_coeff[i];
				
				result_single = result_single >> FPScale8bits;
				result_single = (result_single>TabMax[x & 0x03]) ? TabMax[x & 0x3] : (result_single<16) ? 16 : result_single;
				dst2_ptr[x] = (BYTE)result_single;
				
				current_coeff+=filter_size;
			}
			dst_ptr +=dst_pitch1;
			src_ptr +=src_pitch1;
		}
	}
	else
	{
		// external loop y is much faster
		for (int y = 0; y < height; y++)  
		{
			const short* JPSDR_RESTRICT current_coeff = program->pixel_coefficient;
			BYTE* JPSDR_RESTRICT dst2_ptr = dst_ptr;

			for (int x = 0; x < width; x++)
			{
				const BYTE* JPSDR_RESTRICT src2_ptr = src_ptr + program->pixel_offset[x];
				int resultx8[8] = {rounder,0,0,0,0,0,0,0},resultx4[4] = {0,0,0,0};
				
				for (int i = 0; i < ksmod8; i += 8)
				{
					resultx8[0] += ((short)src2_ptr[i])*current_coeff[i];
					resultx8[1] += ((short)src2_ptr[i+1])*current_coeff[i+1];
					resultx8[2] += ((short)src2_ptr[i+2])*current_coeff[i+2];
					resultx8[3] += ((short)src2_ptr[i+3])*current_coeff[i+3];
					resultx8[4] += ((short)src2_ptr[i+4])*current_coeff[i+4];
					resultx8[5] += ((short)src2_ptr[i+5])*current_coeff[i+5];
					resultx8[6] += ((short)src2_ptr[i+6])*current_coeff[i+6];
					resultx8[7] += ((short)src2_ptr[i+7])*current_coeff[i+7];
				}

				int result_singlex8 = resultx8[0]+resultx8[1]+resultx8[2]+resultx8[3]+resultx8[4]
					+resultx8[5]+resultx8[6]+resultx8[7];

				for (int i = ksmod8; i < ksmod4; i += 4)
				{
					resultx4[0] += ((short)src2_ptr[i])*current_coeff[i];
					resultx4[1] += ((short)src2_ptr[i+1])*current_coeff[i+1];
					resultx4[2] += ((short)src2_ptr[i+2])*current_coeff[i+2];
					resultx4[3] += ((short)src2_ptr[i+3])*current_coeff[i+3];
				}

				int result_singlex4 = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];
				int result_single = result_singlex8 + result_singlex4;

				for (int i = ksmod4; i < kernel_size; i++)
					result_single += ((short)src2_ptr[i])*current_coeff[i];
				
				result_single = result_single >> FPScale8bits;
				result_single = (result_single>val_max) ? val_max : (result_single<val_min) ? val_min : result_single;
				dst2_ptr[x] = (BYTE)result_single;
				
				current_coeff+=filter_size;
			}
			dst_ptr +=dst_pitch1;
			src_ptr +=src_pitch1;
		}
	}
}


template<bool lessthan16bit>
static void resize_h_c_planar_u16(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int height, int bits_per_pixel,const uint8_t range,const bool mode_YUY2)
{
	int filter_size = program->filter_size;

	const uint16_t *src_ptr = (uint16_t *)src8;
	uint16_t *dst_ptr = (uint16_t *)dst8;

	const int src_pitch1 = src_pitch >> 1;
	const int dst_pitch1 = dst_pitch >> 1;

	const int val_min = (range==1) ? 0 : (int)16 << (bits_per_pixel-8);
	const int val_max = ((range==1) || (range==4)) ? ((int)1 << bits_per_pixel)-1 : (range==2) ?
		((int)235 << (bits_per_pixel-8)) : ((int)240 << (bits_per_pixel-8));

	// for 16 bits only
	const short shifttosigned_short = -32768;
	const int shiftfromsigned_int = 32768 << FPScale16bits;

	// perhaps helps vectorizing decision
	const int kernel_size = program->filter_size_real;
	const int ksmod4 = (kernel_size >> 2) << 2;
	
	const int rounder = 1 << (FPScale16bits - 1); // rounder;

	// external loop y is much faster
	for (int y = 0; y < height; y++)
	{
		const short* JPSDR_RESTRICT current_coeff = program->pixel_coefficient;
		uint16_t* JPSDR_RESTRICT dst2_ptr = dst_ptr;

		for (int x = 0; x < width; x++)
		{
			const uint16_t* JPSDR_RESTRICT src2_ptr = src_ptr + program->pixel_offset[x];

			// theoretically, no need for int64 accumulator,
			// sum of coeffs is 1.0 that is (1 << FPScale16bits) in integer arithmetic
			int result_single,resultx4[4] = {rounder,0,0,0};
			
			if JPSDR_CONSTEXPR (!lessthan16bit)
			{
				for (int i = 0; i < ksmod4; i += 4)
				{
					resultx4[0] += ((short)(src2_ptr[i]+shifttosigned_short))*current_coeff[i];
					resultx4[1] += ((short)(src2_ptr[i+1]+shifttosigned_short))*current_coeff[i+1];
					resultx4[2] += ((short)(src2_ptr[i+2]+shifttosigned_short))*current_coeff[i+2];
					resultx4[3] += ((short)(src2_ptr[i+3]+shifttosigned_short))*current_coeff[i+3];
				}

				result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];

				for (int i = ksmod4; i < kernel_size; i++)
					result_single += ((short)(src2_ptr[i]+shifttosigned_short))*current_coeff[i];
				result_single += shiftfromsigned_int;				
			}
			else
			{
				for (int i = 0; i < ksmod4; i += 4)
				{
					resultx4[0] += ((short)src2_ptr[i])*current_coeff[i];
					resultx4[1] += ((short)src2_ptr[i+1])*current_coeff[i+1];
					resultx4[2] += ((short)src2_ptr[i+2])*current_coeff[i+2];
					resultx4[3] += ((short)src2_ptr[i+3])*current_coeff[i+3];
				}

				result_single = resultx4[0]+resultx4[1]+resultx4[2]+resultx4[3];

				for (int i = ksmod4; i < kernel_size; i++)
					result_single += ((short)src2_ptr[i])*current_coeff[i];
			}				

			result_single = result_single >> FPScale16bits;
			result_single = (result_single>val_max) ? val_max : (result_single<val_min) ? val_min : result_single;
			dst2_ptr[x] = (uint16_t)result_single;

			current_coeff += filter_size;
		}
		dst_ptr +=dst_pitch1;
		src_ptr +=src_pitch1;		
	}
}


static void resize_h_c_planar_f(BYTE* dst8, const BYTE* src8, int dst_pitch, int src_pitch, ResamplingProgram* program, int width, int height, int bits_per_pixel,const uint8_t range,const bool mode_YUY2)
{
	int filter_size = program->filter_size;
	
	const float *src_ptr = (float *)src8;
	float *dst_ptr = (float *)dst8;

	const int src_pitch1 = src_pitch >> 2;
	const int dst_pitch1 = dst_pitch >> 2;
	
	// perhaps helps vectorizing decision
	const int kernel_size = program->filter_size_real;
	const int ksmod4 = (kernel_size >> 2) << 2;

	// external loop y is much faster
	for (int y = 0; y < height; y++)
	{
		const float* JPSDR_RESTRICT current_coeff = program->pixel_coefficient_float;
		float* JPSDR_RESTRICT dst2_ptr = dst_ptr;

		for (int x = 0; x < width; x++)
		{
			const float* JPSDR_RESTRICT src2_ptr = src_ptr + program->pixel_offset[x];
			float result[4]={0.0,0.0,0.0,0.0};

			for (int i = 0; i < ksmod4; i += 4)
			{
				result[0] += src2_ptr[i]*current_coeff[i];
				result[1] += src2_ptr[i+1]*current_coeff[i+1];
				result[2] += src2_ptr[i+2]*current_coeff[i+2];
				result[3] += src2_ptr[i+3]*current_coeff[i+3];
			}
			
			float result_single = result[0]+result[1]+result[2]+result[3];
			
			for (int i = ksmod4; i < kernel_size; i++)
				result_single += src2_ptr[i]*current_coeff[i];
			
			dst2_ptr[x] = result_single;
			
			current_coeff += filter_size;
		}
		dst_ptr +=dst_pitch1;
		src_ptr +=src_pitch1;		
	}
}		


/***************************************
****************************************/


// 16 bit float in the resizers. float16_out: -1 keep the source format, 0 32 bit float target, 1 16 bit float
// target (the first pass of a two-pass resize gives 32 bit float to the second, as the float32 wrap did; a 16 bit
// float intermediate would round twice). The programs and the resizers work in 32 bit float.
static void SetupFloat16(const VideoInfo &vi, int float16_out, bool &half_in, bool &half_out, uint8_t &pixelsize, uint8_t &bits_per_pixel, IScriptEnvironment *env)
{
  half_in = vi.IsFloat16();
  half_out = float16_out < 0 ? half_in : float16_out == 1;
  if (half_out && !half_in && !(vi.IsPlanar() && vi.BitsPerComponent() == 32))
    env->ThrowError("ResizeMT: internal error, 16 bit float target needs a 16 or 32 bit float source");
  if (half_in || half_out)
  {
    pixelsize = 4;
    bits_per_pixel = 32;
  }
}

static void SetFloat16OutputFormat(VideoInfo& vi, bool half_in, bool half_out)
{
  if (half_in == half_out) return;
  vi.pixel_type = (vi.pixel_type & ~VideoInfo::CS_Sample_Bits_Mask) |
    (half_out ? VideoInfo::CS_Sample_Bits_F16 : VideoInfo::CS_Sample_Bits_32);
}


/********************************************************************
***** Declare index of new filters for Avisynth's filter engine *****
********************************************************************/


FilteredResizeH::FilteredResizeH( PClip _child, double subrange_left, double subrange_width,int target_width,
	uint8_t _threads,bool _sleep,int range_mode,bool desample,int accuracy,bool negativePrefetch,
	bool _avsp,bool preserve_center,ChromaLocation_e chroma_placement,
	ResamplingFunction* func,IScriptEnvironment* env, int float16_out)
  : GenericVideoFilter(_child),
  resampling_program_luma(nullptr), resampling_program_chroma(nullptr),
  threads(_threads),sleep(_sleep),
  avsp(_avsp)
{
  src_height = vi.height;
  dst_height = vi.height;
  
  pixelsize = (uint8_t)vi.ComponentSize(); // AVS16
  grey = vi.IsY();
  bits_per_pixel = (uint8_t)vi.BitsPerComponent();
  SetupFloat16(vi,float16_out,half_in,half_out,pixelsize,bits_per_pixel,env);
  get_float16_row_functions(env->GetCPUFlags(),half_to_float_row,float_to_half_row);
  isRGBPfamily = vi.IsPlanarRGB() || vi.IsPlanarRGBA();
  isAlphaChannel = vi.IsYUVA() || vi.IsPlanarRGBA();
  mode_YUY2 = vi.IsYUY2();

  Enable_MMX = (env->GetCPUFlags() & CPUF_MMX)!=0;
  Enable_SSE2 = (env->GetCPUFlags() & CPUF_SSE2)!=0;
  Enable_SSE3 = (env->GetCPUFlags() & CPUF_SSE3)!=0;
  Enable_SSSE3 = (env->GetCPUFlags() & CPUF_SSSE3)!=0;
  Enable_SSE4_1 = (env->GetCPUFlags() & CPUF_SSE4_1)!=0;
  Enable_AVX2 = false;
  Enable_AVX512_Base = false;
  Enable_AVX512_Fast = false;
#ifdef AVX2_BUILD_POSSIBLE
  Enable_AVX2 = avsp && ((env->GetCPUFlags() & CPUF_AVX2)!=0);
#endif
#ifdef AVX512_BUILD_POSSIBLE
  Enable_AVX512_Base = avsp && ((env->GetCPUFlags() & CPUF_AVX512_BASE)!=0);
  Enable_AVX512_Fast = avsp && ((env->GetCPUFlags() & CPUF_AVX512_FAST)!=0);
#endif

  double center_pos_h_luma;
  double center_pos_h_chroma;
  GetCenterShiftForResizers(center_pos_h_luma, center_pos_h_chroma, preserve_center, chroma_placement, vi, true); // True for horizontal
  // 3.7.4- parameter, old Avisynth behavior: 0.5, 0.5
  // U and V share the horizontal position for every placement (even "dv"), one chroma program is enough.

  src_width = vi.IsPlanar() ? vi.width : vi.BytesFromPixels(vi.width)/pixelsize;
  dst_width = vi.IsPlanar() ? target_width : vi.BytesFromPixels(target_width)/pixelsize;

	if ((range_mode!=1) && (range_mode!=4))
	{
		if (vi.IsYUV())
		{
			plane_range[0]=2;
			plane_range[1]=3;
			plane_range[2]=3;
		}
		else
		{
			if (grey)
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=(range_mode==0) ? 2 : range_mode;
			}
			else
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=1;
			}
		}
	}
	else
	{
		if (vi.IsRGB()) range_mode=1;

		for (uint8_t i=0; i<3; i++)
			plane_range[i]=range_mode;
	}
	plane_range[3]=1;

	int16_t i;

	ResampleH_MT=StaticThreadpoolH;

	for (i=0; i<MAX_MT_THREADS; i++)
	{
		MT_Thread[i].pClass=this;
		MT_Thread[i].f_process=0;
		MT_Thread[i].thread_Id=(uint8_t)i;
		MT_Thread[i].pFunc=ResampleH_MT;
		
		MT_Data[i].Buf=nullptr;
	}

	UserId=0;
	
	const int shift_w = (!grey && vi.IsPlanar() && !isRGBPfamily) ? vi.GetPlaneWidthSubsampling(PLANAR_U) : 0;
	const int shift_h = (!grey && vi.IsPlanar() && !isRGBPfamily) ? vi.GetPlaneHeightSubsampling(PLANAR_U) : 0;

	if (vi.height<32) threads_number=1;
	else threads_number=threads;

  // Main resampling program
  int SizeH;

  if (desample) resampling_program_luma = func->GetDesamplingProgram(target_width, subrange_left, subrange_width, vi.width, bits_per_pixel,
	  center_pos_h_luma, center_pos_h_luma, // for resizing it's the same for source and dest
	  accuracy, 0, shift_w, SizeH, env);
  else
  {
	  resampling_program_luma = func->GetResamplingProgram(vi.width, subrange_left, subrange_width, target_width, bits_per_pixel,
		  center_pos_h_luma, center_pos_h_luma, // for resizing it's the same for source and dest
		  env);
	  SizeH=dst_width;
  }
  
  if (resampling_program_luma==nullptr)
  {
	  FreeData();
	  if (threads>1) poolInterface->DeAllocateAllThreads(true);
	  if (desample) env->ThrowError("ResizeHMT: Error while GetDesamplingProgram for luma!");
	  else env->ThrowError("ResizeHMT: Error while GetResamplingProgram for luma!");
  }

  if (desample && ((SizeH>vi.width) || (SizeH==-1)))
  {
	  FreeData();
	  if (threads>1) poolInterface->DeAllocateAllThreads(true);
	  if (SizeH>vi.width) env->ThrowError("ResizeHMT: Desampling can only downscale!");
	  else env->ThrowError("ResizeHMT: Matrix can't be reversed!");
  }

  if (vi.IsPlanar() && !grey && !isRGBPfamily)
  {
    const int div   = 1 << shift_w;

	if (desample)
	{
		int SizeOut;

	    resampling_program_chroma = func->GetDesamplingProgram(
		  target_width   >> shift_w,
	      subrange_left   / div,
		  subrange_width  / div,
	      vi.width   >> shift_w,
		  bits_per_pixel,
		  center_pos_h_chroma, center_pos_h_chroma, // horizontal
		  accuracy,SizeH,shift_w,SizeOut,
		  env);
		if (SizeOut==-1)
		{
			FreeData();
			if (threads>1) poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeHMT: Matrix can't be reversed!");
		}
	}
	else
	{
	    resampling_program_chroma = func->GetResamplingProgram(
		  vi.width       >> shift_w,
	      subrange_left   / div,
		  subrange_width  / div,
	      target_width   >> shift_w,
		  bits_per_pixel,
		  center_pos_h_chroma, center_pos_h_chroma, // horizontal
		  env);
	}

	if (resampling_program_chroma==nullptr)
	{
		FreeData();
		if (threads>1) poolInterface->DeAllocateAllThreads(true);
		if (desample) env->ThrowError("ResizeHMT: Error while GetDesamplingProgram for chroma!");
		else env->ThrowError("ResizeHMT: Error while GetResamplingProgram for chroma!");
	}

	const int w_UV=vi.width >> shift_w;
	
	resampler_h_chroma = GetResampler(true,resampling_program_chroma,env);
  }
  
  resampler_h_luma = GetResampler(true,resampling_program_luma,env);
  
  threads_number=CreateMTData(threads_number,src_width,vi.height,SizeH,vi.height,shift_w,shift_h);

	if (threads_number>1)
	{
		if (!poolInterface->GetUserId(UserId))
		{
			FreeData();
			poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeHMT: Error with the TheadPool while getting UserId!");
		}
		if (!poolInterface->EnableAllowSeveral(UserId))
		{
			FreeData();
			poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeHMT: Error with the TheadPool while allowing multiple request on UserId!");
		}
		if (negativePrefetch)
		{
			if (!poolInterface->DisableWaitonRequest(UserId))
			{
				FreeData();
				poolInterface->DeAllocateAllThreads(true);
				env->ThrowError("ResizeHMT: Error with the TheadPool while disabling wait on request on UserId!");
			}
		}
	}

	has_at_least_v8=true;
	try { env->CheckVersion(8); } catch (const AvisynthError&) { has_at_least_v8=false; }

  // Change target video info size
  vi.width =SizeH;
  SetFloat16OutputFormat(vi, half_in, half_out);
}


int __stdcall FilteredResizeH::SetCacheHints(int cachehints,int frame_range)
{
  switch (cachehints)
  {
  case CACHE_GET_MTMODE :
    return MT_NICE_FILTER;
  default :
    return 0;
  }
}


uint8_t FilteredResizeH::CreateMTData(uint8_t max_threads,int32_t src_size_x,int32_t src_size_y,int32_t dst_size_x,int32_t dst_size_y,int UV_w,int UV_h)
{
	if ((max_threads<=1) || (max_threads>threads_number))
	{
		MT_Data[0].top=true;
		MT_Data[0].bottom=true;
		MT_Data[0].src_Y_h_min=0;
		MT_Data[0].dst_Y_h_min=0;
		MT_Data[0].src_Y_h_max=src_size_y;
		MT_Data[0].dst_Y_h_max=dst_size_y;
		MT_Data[0].src_UV_h_min=0;
		MT_Data[0].dst_UV_h_min=0;
		if (UV_h>0)
		{
			MT_Data[0].src_UV_h_max=src_size_y >> UV_h;
			MT_Data[0].dst_UV_h_max=dst_size_y >> UV_h;
		}
		else
		{
			MT_Data[0].src_UV_h_max=src_size_y;
			MT_Data[0].dst_UV_h_max=dst_size_y;
		}
		MT_Data[0].src_Y_w=src_size_x;
		MT_Data[0].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[0].src_UV_w=src_size_x >> UV_w;
			MT_Data[0].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[0].src_UV_w=src_size_x;
			MT_Data[0].dst_UV_w=dst_size_x;
		}
		return(1);
	}

	int32_t _y_min,_dh;
	int32_t src_dh_Y,dst_dh_Y;
	int32_t h_y;
	uint8_t max_src=1,max_dst=1,max;

	dst_dh_Y=(dst_size_y+(uint32_t)max_threads-1)/(uint32_t)max_threads;
	if (dst_dh_Y<16) dst_dh_Y=16;
	if ((dst_dh_Y & 3)!=0) dst_dh_Y=((dst_dh_Y+3) >> 2) << 2;

	if (src_size_y==dst_size_y) src_dh_Y=dst_dh_Y;
	else
	{
		src_dh_Y=(src_size_y+(uint32_t)max_threads-1)/(uint32_t)max_threads;
		if (src_dh_Y<16) src_dh_Y=16;
		if ((src_dh_Y & 3)!=0) src_dh_Y=((src_dh_Y+3) >> 2) << 2;
	}

	_y_min=src_size_y;
	_dh=src_dh_Y;
	h_y=_dh;
	while (h_y<(_y_min-16))
	{
		max_src++;
		h_y+=_dh;
	}

	_y_min=dst_size_y;
	_dh=dst_dh_Y;
	h_y=_dh;
	while (h_y<(_y_min-16))
	{
		max_dst++;
		h_y+=_dh;
	}

	max=(max_src<max_dst) ? max_src:max_dst;

	if (max==1)
	{
		MT_Data[0].top=true;
		MT_Data[0].bottom=true;
		MT_Data[0].src_Y_h_min=0;
		MT_Data[0].dst_Y_h_min=0;
		MT_Data[0].src_Y_h_max=src_size_y;
		MT_Data[0].dst_Y_h_max=dst_size_y;
		MT_Data[0].src_UV_h_min=0;
		MT_Data[0].dst_UV_h_min=0;
		if (UV_h>0)
		{
			MT_Data[0].src_UV_h_max=src_size_y >> UV_h;
			MT_Data[0].dst_UV_h_max=dst_size_y >> UV_h;
		}
		else
		{
			MT_Data[0].src_UV_h_max=src_size_y;
			MT_Data[0].dst_UV_h_max=dst_size_y;
		}
		MT_Data[0].src_Y_w=src_size_x;
		MT_Data[0].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[0].src_UV_w=src_size_x >> UV_w;
			MT_Data[0].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[0].src_UV_w=src_size_x;
			MT_Data[0].dst_UV_w=dst_size_x;
		}
		return(1);
	}

	// Rebalance thread partitions to reduce the size difference
	// between the last partition and the others.
	int32_t tab_src_dh_Y[MAX_MT_THREADS],tab_dst_dh_Y[MAX_MT_THREADS];
	int32_t tab_src_dh_UV[MAX_MT_THREADS],tab_dst_dh_UV[MAX_MT_THREADS];
	int32_t current_dh;
	uint8_t current_i;

	for (uint8_t i=0; i<(max-1); i++)
	{
		tab_src_dh_Y[i]=src_dh_Y;
		tab_dst_dh_Y[i]=dst_dh_Y;		
	}
	tab_src_dh_Y[max-1]=src_size_y-(max-1)*src_dh_Y;
	tab_dst_dh_Y[max-1]=dst_size_y-(max-1)*dst_dh_Y;
	
	current_i=max-2;
	current_dh=src_dh_Y;
	while (tab_src_dh_Y[max-1]>(current_dh+4))
	{
		tab_src_dh_Y[max-1]-=4;
		tab_src_dh_Y[current_i]+=4;
		if (current_i==0)
		{
			current_i=max-2;
			current_dh+=4;
		}
		else current_i--;
	}
	current_i=max-2;
	current_dh=dst_dh_Y;
	while (tab_dst_dh_Y[max-1]>(current_dh+4))
	{
		tab_dst_dh_Y[max-1]-=4;
		tab_dst_dh_Y[current_i]+=4;
		if (current_i==0)
		{
			current_i=max-2;
			current_dh+=4;
		}
		else current_i--;
	}

	if (UV_h>0)
	{
		for (uint8_t i=0; i<max; i++)
		{
			tab_src_dh_UV[i]=tab_src_dh_Y[i]>>UV_h;
			tab_dst_dh_UV[i]=tab_dst_dh_Y[i]>>UV_h;
		}
	}
	else
	{
		for (uint8_t i=0; i<max; i++)
		{
			tab_src_dh_UV[i]=tab_src_dh_Y[i];
			tab_dst_dh_UV[i]=tab_dst_dh_Y[i];
		}
	}

	MT_Data[0].top=true;
	MT_Data[0].bottom=false;
	MT_Data[0].src_Y_h_min=0;
	MT_Data[0].src_Y_h_max=tab_src_dh_Y[0];
	MT_Data[0].dst_Y_h_min=0;
	MT_Data[0].dst_Y_h_max=tab_dst_dh_Y[0];
	MT_Data[0].src_UV_h_min=0;
	MT_Data[0].src_UV_h_max=tab_src_dh_UV[0];
	MT_Data[0].dst_UV_h_min=0;
	MT_Data[0].dst_UV_h_max=tab_dst_dh_UV[0];
	
	for (uint8_t i=1; i<max; i++)
	{
		MT_Data[i].top=false;
		MT_Data[i].bottom=false;
		MT_Data[i].src_Y_h_min=MT_Data[i-1].src_Y_h_max;
		MT_Data[i].src_Y_h_max=MT_Data[i].src_Y_h_min+tab_src_dh_Y[i];
		MT_Data[i].dst_Y_h_min=MT_Data[i-1].dst_Y_h_max;
		MT_Data[i].dst_Y_h_max=MT_Data[i].dst_Y_h_min+tab_dst_dh_Y[i];
		MT_Data[i].src_UV_h_min=MT_Data[i-1].src_UV_h_max;
		MT_Data[i].src_UV_h_max=MT_Data[i].src_UV_h_min+tab_src_dh_UV[i];
		MT_Data[i].dst_UV_h_min=MT_Data[i-1].dst_UV_h_max;
		MT_Data[i].dst_UV_h_max=MT_Data[i].dst_UV_h_min+tab_dst_dh_UV[i];	
	}
	MT_Data[max-1].bottom=true;

	for (uint8_t i=0; i<max; i++)
	{
		MT_Data[i].src_Y_w=src_size_x;
		MT_Data[i].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[i].src_UV_w=src_size_x >> UV_w;
			MT_Data[i].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[i].src_UV_w=src_size_x;
			MT_Data[i].dst_UV_w=dst_size_x;
		}
	}

	return(max);
}


void FilteredResizeH::ResamplerY_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (half_in || half_out)
	{
		BYTE *fsrc=MT_DataGF->Buf;

		// Plane Y
		BYTE *fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size1;
		const int height=MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip1)
		{
			const int rows=min(MT_DataGF->fstrip1,height-y0);
			int in_pitch=MT_DataGF->src_pitch1;
			const BYTE *in=MT_DataGF->src1+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch1),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch1;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst1+(size_t)y0*MT_DataGF->dst_pitch1;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch1 : MT_DataGF->dst_pitch1;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[0],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch1),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst1+(size_t)(y0+y)*MT_DataGF->dst_pitch1),MT_DataGF->dst_Y_w);
			}
		}
    }
	else
		resampler_h_luma(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[0],mode_YUY2);
}


void FilteredResizeH::ResamplerYUV_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (half_in || half_out)
	{
		BYTE *fsrc=MT_DataGF->Buf;

		// Plane Y
		BYTE *fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size1;
		int height=MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip1)
		{
			const int rows=min(MT_DataGF->fstrip1,height-y0);
			int in_pitch=MT_DataGF->src_pitch1;
			const BYTE *in=MT_DataGF->src1+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch1),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch1;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst1+(size_t)y0*MT_DataGF->dst_pitch1;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch1 : MT_DataGF->dst_pitch1;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[0],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch1),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst1+(size_t)(y0+y)*MT_DataGF->dst_pitch1),MT_DataGF->dst_Y_w);
			}
		}

		// Plane U
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size2;
		height=MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip2)
		{
			const int rows=min(MT_DataGF->fstrip2,height-y0);
			int in_pitch=MT_DataGF->src_pitch2;
			const BYTE *in=MT_DataGF->src2+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch2),MT_DataGF->src_UV_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch2;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst2+(size_t)y0*MT_DataGF->dst_pitch2;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch2 : MT_DataGF->dst_pitch2;

			resampler_h_chroma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,rows,
				bits_per_pixel,plane_range[1],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch2),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst2+(size_t)(y0+y)*MT_DataGF->dst_pitch2),MT_DataGF->dst_UV_w);
			}
		}

		// Plane V
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size3;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip3)
		{
			const int rows=min(MT_DataGF->fstrip3,height-y0);
			int in_pitch=MT_DataGF->src_pitch3;
			const BYTE *in=MT_DataGF->src3+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch3),MT_DataGF->src_UV_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch3;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst3+(size_t)y0*MT_DataGF->dst_pitch3;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch3 : MT_DataGF->dst_pitch3;

			resampler_h_chroma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,rows,
				bits_per_pixel,plane_range[2],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch3),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst3+(size_t)(y0+y)*MT_DataGF->dst_pitch3),MT_DataGF->dst_UV_w);
			}
		}
	}
	else
	{
		resampler_h_luma(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[0],mode_YUY2);
		resampler_h_chroma(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min,
			bits_per_pixel,plane_range[1],mode_YUY2);
		resampler_h_chroma(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min,
			bits_per_pixel,plane_range[2],mode_YUY2);
	}
}


void FilteredResizeH::ResamplerYUVA_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (half_in || half_out)
	{
		BYTE *fsrc=MT_DataGF->Buf;

		// Plane Y
		BYTE *fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size1;
		int height=MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip1)
		{
			const int rows=min(MT_DataGF->fstrip1,height-y0);
			int in_pitch=MT_DataGF->src_pitch1;
			const BYTE *in=MT_DataGF->src1+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch1),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch1;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst1+(size_t)y0*MT_DataGF->dst_pitch1;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch1 : MT_DataGF->dst_pitch1;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[0],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch1),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst1+(size_t)(y0+y)*MT_DataGF->dst_pitch1),MT_DataGF->dst_Y_w);
			}
		}

		// Plane A
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size4;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip4)
		{
			const int rows=min(MT_DataGF->fstrip4,height-y0);
			int in_pitch=MT_DataGF->src_pitch4;
			const BYTE *in=MT_DataGF->src4+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch4),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch4;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst4+(size_t)y0*MT_DataGF->dst_pitch4;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch4 : MT_DataGF->dst_pitch4;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[1],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch4),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst4+(size_t)(y0+y)*MT_DataGF->dst_pitch4),MT_DataGF->dst_Y_w);
			}
		}

		// Plane U
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size2;
		height=MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip2)
		{
			const int rows=min(MT_DataGF->fstrip2,height-y0);
			int in_pitch=MT_DataGF->src_pitch2;
			const BYTE *in=MT_DataGF->src2+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch2),MT_DataGF->src_UV_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch2;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst2+(size_t)y0*MT_DataGF->dst_pitch2;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch2 : MT_DataGF->dst_pitch2;

			resampler_h_chroma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,rows,
				bits_per_pixel,plane_range[2],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch2),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst2+(size_t)(y0+y)*MT_DataGF->dst_pitch2),MT_DataGF->dst_UV_w);
			}
		}

		// Plane V
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size3;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip3)
		{
			const int rows=min(MT_DataGF->fstrip3,height-y0);
			int in_pitch=MT_DataGF->src_pitch3;
			const BYTE *in=MT_DataGF->src3+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch3),MT_DataGF->src_UV_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch3;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst3+(size_t)y0*MT_DataGF->dst_pitch3;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch3 : MT_DataGF->dst_pitch3;

			resampler_h_chroma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,rows,
				bits_per_pixel,plane_range[3],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch3),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst3+(size_t)(y0+y)*MT_DataGF->dst_pitch3),MT_DataGF->dst_UV_w);
			}
		}
	}
	else
	{
		resampler_h_luma(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[0],mode_YUY2);
		resampler_h_chroma(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min,
			bits_per_pixel,plane_range[1],mode_YUY2);
		resampler_h_chroma(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chroma,MT_DataGF->dst_UV_w,MT_DataGF->dst_UV_h_max-MT_DataGF->dst_UV_h_min,
			bits_per_pixel,plane_range[2],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[3],mode_YUY2);
	}
}


void FilteredResizeH::ResamplerRGB_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (half_in || half_out)
	{
		BYTE *fsrc=MT_DataGF->Buf;

		// Plane G
		BYTE *fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size1;
		int height=MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip1)
		{
			const int rows=min(MT_DataGF->fstrip1,height-y0);
			int in_pitch=MT_DataGF->src_pitch1;
			const BYTE *in=MT_DataGF->src1+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch1),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch1;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst1+(size_t)y0*MT_DataGF->dst_pitch1;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch1 : MT_DataGF->dst_pitch1;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[0],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch1),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst1+(size_t)(y0+y)*MT_DataGF->dst_pitch1),MT_DataGF->dst_Y_w);
			}
		}

		// Plane B
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size2;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip2)
		{
			const int rows=min(MT_DataGF->fstrip2,height-y0);
			int in_pitch=MT_DataGF->src_pitch2;
			const BYTE *in=MT_DataGF->src2+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch2),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch2;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst2+(size_t)y0*MT_DataGF->dst_pitch2;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch2 : MT_DataGF->dst_pitch2;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[1],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch2),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst2+(size_t)(y0+y)*MT_DataGF->dst_pitch2),MT_DataGF->dst_Y_w);
			}
		}

		// Plane R
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size3;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip3)
		{
			const int rows=min(MT_DataGF->fstrip3,height-y0);
			int in_pitch=MT_DataGF->src_pitch3;
			const BYTE *in=MT_DataGF->src3+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch3),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch3;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst3+(size_t)y0*MT_DataGF->dst_pitch3;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch3 : MT_DataGF->dst_pitch3;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[2],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch3),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst3+(size_t)(y0+y)*MT_DataGF->dst_pitch3),MT_DataGF->dst_Y_w);
			}
		}
	}
	else
	{
		resampler_h_luma(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[0],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[1],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[2],mode_YUY2);
	}
}


void FilteredResizeH::ResamplerRGBA_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (half_in || half_out)
	{
		BYTE *fsrc=MT_DataGF->Buf;

		// Plane G
		BYTE *fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size1;
		int height=MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip1)
		{
			const int rows=min(MT_DataGF->fstrip1,height-y0);
			int in_pitch=MT_DataGF->src_pitch1;
			const BYTE *in=MT_DataGF->src1+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch1),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch1;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst1+(size_t)y0*MT_DataGF->dst_pitch1;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch1 : MT_DataGF->dst_pitch1;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[0],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch1),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst1+(size_t)(y0+y)*MT_DataGF->dst_pitch1),MT_DataGF->dst_Y_w);
			}
		}

		// Plane B
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size2;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip2)
		{
			const int rows=min(MT_DataGF->fstrip2,height-y0);
			int in_pitch=MT_DataGF->src_pitch2;
			const BYTE *in=MT_DataGF->src2+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch2),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch2;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst2+(size_t)y0*MT_DataGF->dst_pitch2;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch2 : MT_DataGF->dst_pitch2;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[1],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch2),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst2+(size_t)(y0+y)*MT_DataGF->dst_pitch2),MT_DataGF->dst_Y_w);
			}
		}

		// Plane R
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size3;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip3)
		{
			const int rows=min(MT_DataGF->fstrip3,height-y0);
			int in_pitch=MT_DataGF->src_pitch3;
			const BYTE *in=MT_DataGF->src3+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch3),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch3;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst3+(size_t)y0*MT_DataGF->dst_pitch3;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch3 : MT_DataGF->dst_pitch3;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[2],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch3),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst3+(size_t)(y0+y)*MT_DataGF->dst_pitch3),MT_DataGF->dst_Y_w);
			}
		}

		// Plane A
		fdst=MT_DataGF->Buf+MT_DataGF->fsrc_size4;

		for (int y0=0; y0<height; y0+=MT_DataGF->fstrip4)
		{
			const int rows=min(MT_DataGF->fstrip4,height-y0);
			int in_pitch=MT_DataGF->src_pitch4;
			const BYTE *in=MT_DataGF->src4+(size_t)y0*in_pitch;

			if (half_in)
			{
				for (int y=0; y<rows; y++)
					half_to_float_row(reinterpret_cast<const uint16_t*>(in+(size_t)y*in_pitch),
						reinterpret_cast<float*>(fsrc+(size_t)y*MT_DataGF->fsrc_pitch4),MT_DataGF->src_Y_w);
				in=fsrc;
				in_pitch=MT_DataGF->fsrc_pitch4;
			}
			
			BYTE *out=half_out ? fdst : MT_DataGF->dst4+(size_t)y0*MT_DataGF->dst_pitch4;
			const int out_pitch = half_out ? MT_DataGF->fdst_pitch4 : MT_DataGF->dst_pitch4;

			resampler_h_luma(out,in,out_pitch,in_pitch,
				MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,rows,
				bits_per_pixel,plane_range[3],mode_YUY2);

			if (half_out)
			{
				for (int y=0; y<rows; y++)
					float_to_half_row(reinterpret_cast<const float*>(fdst+(size_t)y*MT_DataGF->fdst_pitch4),
						reinterpret_cast<uint16_t*>(MT_DataGF->dst4+(size_t)(y0+y)*MT_DataGF->dst_pitch4),MT_DataGF->dst_Y_w);
			}
		}


	}
	else
	{
		resampler_h_luma(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[0],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[1],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[2],mode_YUY2);
		resampler_h_luma(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->dst_Y_w,MT_DataGF->dst_Y_h_max-MT_DataGF->dst_Y_h_min,
			bits_per_pixel,plane_range[3],mode_YUY2);
	}
}



void FilteredResizeH::StaticThreadpoolH(void *ptr)
{
	Public_MT_Data_Thread *data=(Public_MT_Data_Thread *)ptr;
	FilteredResizeH *ptrClass=(FilteredResizeH *)data->pClass;
	MT_Data_Info_ResampleMT *MT_DataGF=((MT_Data_Info_ResampleMT *)data->pData)+data->thread_Id;

	switch(data->f_process)
	{
		case 1 : ptrClass->ResamplerY_MT(MT_DataGF);
			break;
		case 2 : ptrClass->ResamplerYUV_MT(MT_DataGF);
			break;
		case 3 : ptrClass->ResamplerYUVA_MT(MT_DataGF);
			break;
		case 4 : ptrClass->ResamplerRGB_MT(MT_DataGF);
			break;
		case 5 : ptrClass->ResamplerRGBA_MT(MT_DataGF);
			break;
		default : break;
	}
}


static void FreeFloat16Buffers(uint8_t threads_number, MT_Data_Info_ResampleMT Data_MT[], IScriptEnvironment *env)
{
	for(int16_t i=(int16_t)threads_number-1; i>=0; i--)
	{
		if (Data_MT[i].Buf!=nullptr)
		{
			env->Free(Data_MT[i].Buf);
			Data_MT[i].Buf=nullptr;
		}
	}
}

PVideoFrame __stdcall FilteredResizeH::GetFrame(int n, IScriptEnvironment* env)
{
  PVideoFrame src = child->GetFrame(n, env);
  PVideoFrame dst = (has_at_least_v8)?env->NewVideoFrameP(vi,&src):env->NewVideoFrame(vi,64);
  
  const int src_pitch_1 = src->GetPitch();
  const int dst_pitch_1 = dst->GetPitch();
  const BYTE *srcp_1 = src->GetReadPtr();
        BYTE *dstp_1 = dst->GetWritePtr();

	const int src_pitch_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetPitch(PLANAR_U) : (isRGBPfamily) ? src->GetPitch(PLANAR_B) : 0;
	const int dst_pitch_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetPitch(PLANAR_U) : (isRGBPfamily) ? dst->GetPitch(PLANAR_B) : 0;
	const BYTE *srcp_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetReadPtr(PLANAR_U) : (isRGBPfamily) ? src->GetReadPtr(PLANAR_B) : nullptr;
	BYTE *dstp_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetWritePtr(PLANAR_U) : (isRGBPfamily) ? dst->GetWritePtr(PLANAR_B) : nullptr;

	const int src_pitch_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetPitch(PLANAR_V) : (isRGBPfamily) ? src->GetPitch(PLANAR_R) : 0;
	const int dst_pitch_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetPitch(PLANAR_V) : (isRGBPfamily) ? dst->GetPitch(PLANAR_R) : 0;
	const BYTE *srcp_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetReadPtr(PLANAR_V) : (isRGBPfamily) ? src->GetReadPtr(PLANAR_R) : nullptr;
	BYTE *dstp_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetWritePtr(PLANAR_V) : (isRGBPfamily) ? dst->GetWritePtr(PLANAR_R) : nullptr;
	
	const int src_pitch_4 = (isAlphaChannel) ? src->GetPitch(PLANAR_A) : 0;
	const int dst_pitch_4 = (isAlphaChannel) ? dst->GetPitch(PLANAR_A) : 0;
	const BYTE *srcp_4 = (isAlphaChannel) ? src->GetReadPtr(PLANAR_A) : nullptr;
	BYTE *dstp_4 = (isAlphaChannel) ? dst->GetWritePtr(PLANAR_A) : nullptr;

	Public_MT_Data_Thread MT_ThreadGF[MAX_MT_THREADS];
	MT_Data_Info_ResampleMT MT_DataGF[MAX_MT_THREADS];

  memcpy(MT_ThreadGF,MT_Thread,sizeof(MT_Thread));
  memcpy(MT_DataGF,MT_Data,sizeof(MT_Data));

  for(uint8_t i=0; i<threads_number; i++)
	MT_ThreadGF[i].pData=(void *)MT_DataGF;
	
  int8_t idxPool=-1;

	//FLOAT16
	if (half_in || half_out)
	{
		for(uint8_t i=0; i<threads_number; i++)
		{
			MT_DataGF[i].fsrc_pitch1=AlignNumber(MT_DataGF[i].src_Y_w*(int)sizeof(float),FRAME_ALIGN);
			MT_DataGF[i].fdst_pitch1=AlignNumber(MT_DataGF[i].dst_Y_w*(int)sizeof(float),FRAME_ALIGN);
			MT_DataGF[i].fstrip1=max(1,min(MT_Data[i].dst_Y_h_max-MT_Data[i].dst_Y_h_min,resampling_program_luma->max_scanlines));
			MT_DataGF[i].fsrc_size1=half_in ? (size_t)MT_DataGF[i].fsrc_pitch1*MT_DataGF[i].fstrip1+FRAME_ALIGN:0;
			MT_DataGF[i].fdst_size1=half_out ? (size_t)MT_DataGF[i].fdst_pitch1*MT_DataGF[i].fstrip1+FRAME_ALIGN:0;
			
			if (!grey && vi.IsPlanar())
			{
				MT_DataGF[i].fsrc_pitch2=AlignNumber(MT_DataGF[i].src_UV_w*(int)sizeof(float),FRAME_ALIGN);
				MT_DataGF[i].fsrc_pitch3=AlignNumber(MT_DataGF[i].src_UV_w*(int)sizeof(float),FRAME_ALIGN);

				MT_DataGF[i].fdst_pitch2=AlignNumber(MT_DataGF[i].dst_UV_w*(int)sizeof(float),FRAME_ALIGN);
				MT_DataGF[i].fdst_pitch3=AlignNumber(MT_DataGF[i].dst_UV_w*(int)sizeof(float),FRAME_ALIGN);

				if (!isRGBPfamily)
				{
					MT_DataGF[i].fstrip2=max(1,min(MT_Data[i].dst_UV_h_max-MT_Data[i].dst_UV_h_min,resampling_program_chroma->max_scanlines));
					MT_DataGF[i].fstrip3=max(1,min(MT_Data[i].dst_UV_h_max-MT_Data[i].dst_UV_h_min,resampling_program_chroma->max_scanlines));
				}
				else
				{
					MT_DataGF[i].fstrip2=max(1,min(MT_Data[i].dst_UV_h_max-MT_Data[i].dst_UV_h_min,resampling_program_luma->max_scanlines));
					MT_DataGF[i].fstrip3=max(1,min(MT_Data[i].dst_UV_h_max-MT_Data[i].dst_UV_h_min,resampling_program_luma->max_scanlines));
				}

				MT_DataGF[i].fsrc_size2=half_in ? (size_t)MT_DataGF[i].fsrc_pitch2*MT_DataGF[i].fstrip2+FRAME_ALIGN:0;
				MT_DataGF[i].fsrc_size3=half_in ? (size_t)MT_DataGF[i].fsrc_pitch3*MT_DataGF[i].fstrip3+FRAME_ALIGN:0;
				
				MT_DataGF[i].fdst_size2=half_out ? (size_t)MT_DataGF[i].fdst_pitch2*MT_DataGF[i].fstrip2+FRAME_ALIGN:0;
				MT_DataGF[i].fdst_size3=half_out ? (size_t)MT_DataGF[i].fdst_pitch3*MT_DataGF[i].fstrip3+FRAME_ALIGN:0;

				if (isAlphaChannel)
				{
					MT_DataGF[i].fsrc_pitch4=AlignNumber(MT_DataGF[i].src_Y_w*(int)sizeof(float),FRAME_ALIGN);
					MT_DataGF[i].fdst_pitch4=AlignNumber(MT_DataGF[i].dst_Y_w*(int)sizeof(float),FRAME_ALIGN);
					MT_DataGF[i].fstrip4=max(1,min(MT_Data[i].dst_Y_h_max-MT_Data[i].dst_Y_h_min,resampling_program_luma->max_scanlines));
					MT_DataGF[i].fsrc_size4=half_in ? (size_t)MT_DataGF[i].fsrc_pitch4*MT_DataGF[i].fstrip4+FRAME_ALIGN:0;
					MT_DataGF[i].fdst_size4=half_out ? (size_t)MT_DataGF[i].fdst_pitch4*MT_DataGF[i].fstrip4+FRAME_ALIGN:0;
				}
				else
				{
					MT_DataGF[i].fsrc_pitch4=0;
					MT_DataGF[i].fdst_pitch4=0;
					MT_DataGF[i].fstrip4=0;
					MT_DataGF[i].fsrc_size4=0;
					MT_DataGF[i].fdst_size4=0;
				}
			}
			else
			{
				MT_DataGF[i].fsrc_pitch2=0;
				MT_DataGF[i].fsrc_pitch3=0;
				MT_DataGF[i].fsrc_pitch4=0;
				
				MT_DataGF[i].fdst_pitch2=0;
				MT_DataGF[i].fdst_pitch3=0;
				MT_DataGF[i].fdst_pitch4=0;
				
				MT_DataGF[i].fstrip2=0;
				MT_DataGF[i].fstrip3=0;
				MT_DataGF[i].fstrip4=0;

				MT_DataGF[i].fsrc_size2=0;
				MT_DataGF[i].fsrc_size3=0;
				MT_DataGF[i].fsrc_size4=0;

				MT_DataGF[i].fdst_size2=0;
				MT_DataGF[i].fdst_size3=0;
				MT_DataGF[i].fdst_size4=0;
			}
			
			size_t BufSize=MT_DataGF[i].fsrc_size1+MT_DataGF[i].fdst_size1;

			BufSize=max(BufSize,MT_DataGF[i].fsrc_size2+MT_DataGF[i].fdst_size2);
			BufSize=max(BufSize,MT_DataGF[i].fsrc_size3+MT_DataGF[i].fdst_size3);
			BufSize=max(BufSize,MT_DataGF[i].fsrc_size4+MT_DataGF[i].fdst_size4);

			MT_DataGF[i].Buf=static_cast<BYTE*>(env->Allocate(BufSize+FRAME_ALIGN,FRAME_ALIGN,AVS_POOLED_ALLOC));
			if (MT_DataGF[i].Buf==nullptr)
			{
				FreeFloat16Buffers(threads_number,MT_DataGF,env);
				env->ThrowError("ResizeHMT: Could not reserve memory for FLOAT16 buffer in a resampler!");
			}
		}
	}


	if (threads_number>1)
	{
		if ((!poolInterface->RequestThreadPool(UserId,idxPool,threads_number,MT_ThreadGF)) || (idxPool==-1))
		{
			if (half_in || half_out) FreeFloat16Buffers(threads_number,MT_DataGF,env);
			env->ThrowError("ResizeHMT: Error with the TheadPool while requesting threadpool!");
		}
	}
 
	for(uint8_t i=0; i<threads_number; i++)
	{
		MT_DataGF[i].src1=srcp_1+(MT_Data[i].src_Y_h_min*src_pitch_1);
		MT_DataGF[i].src2=srcp_2+(MT_Data[i].src_UV_h_min*src_pitch_2);
		MT_DataGF[i].src3=srcp_3+(MT_Data[i].src_UV_h_min*src_pitch_3);
		MT_DataGF[i].src4=srcp_4+(MT_Data[i].src_Y_h_min*src_pitch_4);
		MT_DataGF[i].src_pitch1=src_pitch_1;
		MT_DataGF[i].src_pitch2=src_pitch_2;
		MT_DataGF[i].src_pitch3=src_pitch_3;
		MT_DataGF[i].src_pitch4=src_pitch_4;
		MT_DataGF[i].dst1=dstp_1+(MT_Data[i].dst_Y_h_min*dst_pitch_1);
		MT_DataGF[i].dst2=dstp_2+(MT_Data[i].dst_UV_h_min*dst_pitch_2);
		MT_DataGF[i].dst3=dstp_3+(MT_Data[i].dst_UV_h_min*dst_pitch_3);
		MT_DataGF[i].dst4=dstp_4+(MT_Data[i].dst_Y_h_min*dst_pitch_4);
		MT_DataGF[i].dst_pitch1=dst_pitch_1;
		MT_DataGF[i].dst_pitch2=dst_pitch_2;
		MT_DataGF[i].dst_pitch3=dst_pitch_3;
		MT_DataGF[i].dst_pitch4=dst_pitch_4;
		MT_DataGF[i].resampling_program_luma=resampling_program_luma;
		MT_DataGF[i].resampling_program_chroma=resampling_program_chroma;
	}

	uint8_t f_proc=1; // Default
		
	if (grey) f_proc=1;
	else
	{
		if (vi.IsPlanar() && !isRGBPfamily) f_proc=(isAlphaChannel) ? 3:2;
		else
		{
			if (isRGBPfamily) f_proc=(isAlphaChannel) ? 5:4;
		}
	}

	if (threads_number>1)
	{
		for(uint8_t i=0; i<threads_number; i++)
			MT_ThreadGF[i].f_process=f_proc;
		if (poolInterface->StartThreads(UserId,idxPool)) poolInterface->WaitThreadsEnd(UserId,idxPool);

		for(uint8_t i=0; i<threads_number; i++)
			MT_ThreadGF[i].f_process=0;

		poolInterface->ReleaseThreadPool(UserId,sleep,idxPool);
	}
	else
	{
		// Do resizing
		switch(f_proc)
		{
			case 1 : ResamplerY_MT(MT_DataGF);
				break;
			case 2 : ResamplerYUV_MT(MT_DataGF);
				break;
			case 3 : ResamplerYUVA_MT(MT_DataGF);
				break;
			case 4 : ResamplerRGB_MT(MT_DataGF);
				break;
			case 5 : ResamplerRGBA_MT(MT_DataGF);
				break;
			default : break;
		}
	}

	if (half_in || half_out) FreeFloat16Buffers(threads_number,MT_DataGF,env);

  return dst;
}


ResamplerH FilteredResizeH::GetResampler(bool aligned, ResamplingProgram* program, IScriptEnvironment* env)
{
	int simd_coeff_count_padding = 8; // even for _ks16_float this is enough, it works differently inside

	if (Enable_SSSE3)
	{
		// both 8 and 16 bit SSSE3 and AVX2 horizontal resizer benefits from 16 pixels/cycle
		// float is also using 32 bytes, but as 32/sizeof(float) = 8, then don't need 16
		if (pixelsize == 1 || pixelsize == 2) simd_coeff_count_padding = 16;
	}

	// Not only does it prepare and pad for SIMD/vector code, but it also corrects, reorders, and equalizes coefficients 
	// at the right and bottom ends, since we may have variable kernel sizes due to boundary conditions.
	resize_prepare_coeffs(program, env, simd_coeff_count_padding);

	if (pixelsize==1)
	{
		if (Enable_SSSE3)
		{
#ifdef AVX512_BUILD_POSSIBLE
			if (Enable_AVX512_Base)
			{
				//
				// AVX-512 uint8 horizontal resizer selection (pretransposed-coeffs variants, normal builds):
				//
				// Function                                  | Pixels/iter | Source window | Use case
				// ------------------------------------------|-------------|---------------|------------------------------------------
				// mpz_ks4_pretransposed_coeffs              |     64      |  128 bytes    | filter_size <= 4, upscale / mild downscale
				// mpz_ks8_pretransposed_coeffs              |     64      |  128 bytes    | filter_size <= 8, upscale / mild downscale (1st choice)
				// 2s32_ks8_pretransposed_coeffs             |   2x32      | 2x128 bytes   | filter_size <= 8, heavier downscale (~0.5x), two independent source strips
				// mpz_ks16_pretransposed_coeffs             |     32      |  128 bytes    | filter_size <= 16, upscale / mild downscale
				// 2s32_ks64_pretransposed_coeffs            |   2x32      | 2x128 bytes   | filter_size up to ~64, variable inner loop over taps
				//
				// "mpz" = maskz-permutex: single 128-byte source window per 64 (or 32) target pixels.
				// "2s32" = two strips of 32: two independent 128-byte windows to cover wider source spans.
				// VNNI path: uses native vpermi2b (VBMI) + dpwssd. BASE path: simulates vpermi2b via
				// precomputed word-index/shift-amount pairs fed to vpermw+vpsrlvw (avoids costly VBMI instruction).
				//
				if (program->filter_size_real<=4)
				{
					if (!program->resize_h_planar_gather_permutex_vstripe_check(64/*iSamplesInTheGroup*/, 128/*permutex_index_diff_limit*/, 4/*kernel_size*/))
					{
						/*
						(Rocket Lake i7 - 11700, Expr-vertical-stripes + BicubicResize(width*2,height))
						Contenders
						AVX512 Fast
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks4_vnni  2760fps (VNNI is not even really used in clangcl)
						resize_h_planar_uint8_avx512_permutex_vstripe_ks4_vbmi      2548fps
						AVX512 base; No VNNI, No VBMI, both simulating the 8 bit VBMI shuffle
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks4_base  1478fps (register pressure - twice as much _mm512_permutex2var_epi8
																								simulation than non-mpz)
						resize_h_planar_uint8_avx512_permutex_vstripe_ks4_base      2493fps (despite the _mm512_permutex2var_epi8 simulation,
																								this is only 2-3% slower than vbmi version
						resizer_h_avx2_generic_uint8_t                               752fps

						Winners: (Fast) resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks4_vnni
								(Base) resize_h_planar_uint8_avx512_permutex_vstripe_ks4_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 4/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (Enable_AVX512_Fast) return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks4_pretransposed_coeffs_vnni;
						else return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks4_pretransposed_coeffs_base;
					}
				}
				if (program->filter_size_real<=8)
				{
					/*
					resize_h_planar_uint8_avx512_permutex_vstripe_2s32_ks8
					- support more downsampling ratios, like
					Bicubic/BilinearResize(width/2) and even SinPowResize(width/2) for downsampling of UHD 4k to FHD is working.
					- Expected to support scaling ratios from about a bit below 0.5 to infinity (with filter support <=2).

					resize_h_planar_uint8_avx512_permutex_vstripe_ks8
					- faster with scale ratios from about 1.0 to infinity (with filter support <=4).

					These two functions selected in order from faster to slower.
					*/
					// first try faster ks8
					if (!program->resize_h_planar_gather_permutex_vstripe_check(64/*iSamplesInTheGroup*/, 128/*permutex_index_diff_limit*/, 8/*kernel_size*/))
					{
						/*
						Contenders
						AVX512 Fast
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks8_vnni  3420fps
						resize_h_planar_uint8_avx512_permutex_vstripe_ks8_vbmi      3240fps
						AVX512 base
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks8_base  1720fps (register pressure)
						resize_h_planar_uint8_avx512_permutex_vstripe_ks8_base      2940fps

						Winners: (Fast) resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks8_vnni
								(Base) resize_h_planar_uint8_avx512_permutex_vstripe_ks8_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 8/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (Enable_AVX512_Fast) return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks8_pretransposed_coeffs_vnni;
						else return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks8_pretransposed_coeffs_base;
					}
					// slower ks8 but more downsample ratio for /2
					if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 128/*permutex_index_diff_limit*/, 8/*kernel_size*/))
					{
						if (!resize_prepare_coeffs_AVX512_H(program,32/*iSamplesInTheGroup*/, 2/*iGroupsCount*/, 8/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (Enable_AVX512_Fast) return resize_h_planar_uint8_avx512_permutex_vstripe_2s32_ks8_pretransposed_coeffs_vnni;
						else return resize_h_planar_uint8_avx512_permutex_vstripe_2s32_ks8_pretransposed_coeffs_base;
					}
				}
				if (program->filter_size_real<=16)
				{
					// yes: LanczosResize(int(width*0.9 + 0.5), height, taps=4) kernel size 9 (K)
					// yes: LanczosResize(int(width*1.1 + 0.5), height, taps=5) kernel size 10 (L)
					// yes: LanczosResize(int(width*1.1 + 0.5), height, taps=6) kernel size 12 (M)
					// yes: LanczosResize(int(width*0.5 + 0.5), height, taps=3) kernel size 12 (N)
					//		(in float only 2s8_ks16 covered this resampling ratio)
					if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 128/*permutex_index_diff_limit*/, 16/*kernel_size*/))
					{
						/*
						Contenders:
						AVX512 fast
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks16_vnni  3440fps
						resize_h_planar_uint8_avx512_permutex_vstripe_ks16_vbmi      3037fps
						AVX512 base
						resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks16_base  1686fps (register pressure)
						resize_h_planar_uint8_avx512_permutex_vstripe_ks16_base      2909fps

						Winners: (Fast) resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks16_vnni
								(Base) resize_h_planar_uint8_avx512_permutex_vstripe_ks16_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,32/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 16/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (Enable_AVX512_Fast) return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks16_pretransposed_coeffs_vnni;
						else return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_ks16_pretransposed_coeffs_base;
					}
				}
				if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 128/*permutex_index_diff_limit*/, program->filter_size_real/*kernel_size*/))
				{
					if (!resize_prepare_coeffs_AVX512_H(program,32/*iSamplesInTheGroup*/, 2/*iGroupsCount*/, 0/*fixed_kernel_size: variable-loop kernel*/))
					{
						program->FreeData();
						env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
					}
					if (Enable_AVX512_Fast) return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_2s32_ks64_pretransposed_coeffs_vnni;
					else return resize_h_planar_uint8_avx512_permutex_vstripe_mpz_2s32_ks64_pretransposed_coeffs_base;
				}
				
				return resizer_h_avx2_generic_uint8_t;
			}
			else
#endif
			{
#ifdef AVX2_BUILD_POSSIBLE
				if (Enable_AVX2) return resizer_h_avx2_generic_uint8_t;
				else
#endif			
				{
					return resizer_h_ssse3_generic_uint8_16<uint8_t, true>;
				}
			}
		}
		else return resize_h_c_planar_u8;
	}
	else if (pixelsize==2)
	{ 
		if (Enable_SSSE3)
		{
#ifdef AVX512_BUILD_POSSIBLE
			if (Enable_AVX512_Base)
			{
				if (program->filter_size_real<=4)
				{
					if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 64/*permutex_index_diff_limit*/, 4/*kernel_size*/))
					{
						/*
						Contenders :
						AVX512 Fast
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks4_vnni 2578fps
						resize_h_planar_uint16_avx512_permutex_vstripe_ks4         2310fps (only base)
						AVX512 Base
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks4_base 2556fps
						resize_h_planar_uint16_avx512_permutex_vstripe_ks4         2310fps (only base)
						Fazit: The MP versions' difference is only two VNNI instructions between BASE/FAST,
									in benchmarks zero visible speed benefit is seen.
						Winners: (Both mp) (Fast) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks4_vnni
											(Base) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks4_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 4/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (bits_per_pixel<16)
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks4_pretransposed_coeffs_vnni<true>; // true: lessthan16bit
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks4_pretransposed_coeffs_base<true>;
						}
						else
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks4_pretransposed_coeffs_vnni<false>;
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks4_pretransposed_coeffs_base<false>;
						}
					}
				}
				if (program->filter_size_real<=8)
				{
					if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 64/*permutex_index_diff_limit*/, 8/*kernel_size*/))
					{
						/*
						Contenders:
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_vnni
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_base
						resize_h_planar_uint16_avx512_permutex_vstripe_ks8  (base avx512 only, no special intructions)
						Fazit: The MP versions' difference is only two VNNI instructions between BASE/FAST,
									in benchmarks 1-2% visible speed benefit is seen.
						Winners: (Both mp) (Fast) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_vnni
											(Base) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 8/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (bits_per_pixel<16)
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks8_pretransposed_coeffs_vnni<true>; // true: lessthan16bit
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks8_pretransposed_coeffs_base<true>;
						}
						else
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks8_pretransposed_coeffs_vnni<false>;
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_2s32_ks8_pretransposed_coeffs_base<false>;
						}
					}
					// 
					// Analysis                                                        C_VNNI C_BASE E_VNNI E_BASE R_VNNI R_BASE
					// resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks8       3588   3604   3576  3601    3426  3611 [fps]
					// resize_h_planar_uint16_avx512_permutex_vstripe_2s16_ks8          3383   3269   3378  3287    3293  3270
					// Case C LanczosResize(int(width*0.5 + 0.5), height, taps=1) kernel size 4, downsampling
					// Case E LanczosResize(int(width*0.5 + 0.5), height, taps=2) kernel size 8
					// Case R: LanczosResize(int(width*0.5 + 0.5), height, taps=2) kernel size 8
					if (!program->resize_h_planar_gather_permutex_vstripe_check(16/*iSamplesInTheGroup*/, 64/*permutex_index_diff_limit*/, 8/*kernel_size*/))
					{
						if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 8/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (bits_per_pixel<16)
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks8_pretransposed_coeffs_vnni<true>; // true: lessthan16bit
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks8_pretransposed_coeffs_base<true>;
						}
						else
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks8_pretransposed_coeffs_vnni<false>;
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks8_pretransposed_coeffs_base<false>;
						}
					}
				}
				if (program->filter_size_real<=16)
				{
					if (!program->resize_h_planar_gather_permutex_vstripe_check(32/*iSamplesInTheGroup*/, 64/*permutex_index_diff_limit*/, 16/*kernel_size*/))
					{
						// yes: LanczosResize(int(width*0.9 + 0.5), height, taps=4) kernel size 9 (K)
						// yes: LanczosResize(int(width*1.1 + 0.5), height, taps=5) kernel size 10 (L)
						// yes: LanczosResize(int(width*1.1 + 0.5), height, taps=6) kernel size 12 (M)
						// no:  LanczosResize(int(width*0.5 + 0.5), height, taps=3) kernel size 12 (N)
						//		(in float only 2s8_ks16 covered this resampling ratio)
						/*
						Contenders (none):
						AVX512 Fast
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_vnni 1851 1853 2189
						AVX512 Base
						resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_base 1889 1869 2203
								(? within measurement error, but quicker than VNNI??)
						resizer_h_avx2_generic_uint16_t (fallback)                  1156 1085 1292
						Winners: (Both mp) (Fast) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_vnni
											(Base) resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks8_base
						*/
						if (!resize_prepare_coeffs_AVX512_H(program,32/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 16/*fixed_kernel_size*/))
						{
							program->FreeData();
							env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
						}
						if (bits_per_pixel<16)
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_pretransposed_coeffs_vnni<true>; // true: lessthan16bit
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_pretransposed_coeffs_base<true>;
						}
						else
						{
							if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_pretransposed_coeffs_vnni<false>;
							else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_ks16_pretransposed_coeffs_base<false>;
						}
					}
				}
				// "ks48" catch-all: handles any filter_size_real that fits within the
				// _mm512_permutex2var_epi16 index range of 64 uint16 elements (two ZMMs).
				// The check condition is: pixel_offset[x+15] - pixel_offset[x] + filter_size_real - 1 < 64.
				// At 1:1 scale the 16-pixel group spans 15 source positions, leaving room for
				// filter_size_real up to 48 (max even value: 15 + 48 - 1 = 62 < 64; 49 rounds up
				// to 50 → 15 + 49 = 64, fails). For downscaling the offset span grows and the
				// usable kernel shrinks — the check enforces this automatically per x-group.
				// The function itself has no hard 48 limit; it loops over filter_size_real directly.
				if (!program->resize_h_planar_gather_permutex_vstripe_check(16/*iSamplesInTheGroup*/, 64/*permutex_index_diff_limit*/, program->filter_size_real/*kernel_size*/))
				{
					if (!resize_prepare_coeffs_AVX512_H(program,64/*iSamplesInTheGroup*/, 1/*iGroupsCount*/, 0/*fixed_kernel_size: variable-loop kernel*/))
					{
						program->FreeData();
						env->ThrowError("Error within resize_prepare_coeffs_AVX512_H");
					}
					if (bits_per_pixel<16)
					{
						if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks48_pretransposed_coeffs_vnni<true>; // true: lessthan16bit
						else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks48_pretransposed_coeffs_base<true>;
					}
					else
					{
						if (Enable_AVX512_Fast) return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks48_pretransposed_coeffs_vnni<false>;
						else return resize_h_planar_uint16_avx512_permutex_vstripe_mp_4s16_ks48_pretransposed_coeffs_base<false>;
					}
				}
				
				if(bits_per_pixel<16) return resizer_h_avx2_generic_uint16_t<true>;
				else return resizer_h_avx2_generic_uint16_t<false>;
			}
			else
#endif
			{
#ifdef AVX2_BUILD_POSSIBLE				
				if (Enable_AVX2)
				{
					if(bits_per_pixel<16) return resizer_h_avx2_generic_uint16_t<true>;
					else return resizer_h_avx2_generic_uint16_t<false>;
				}
				else
#endif
				{
					if (bits_per_pixel<16) return resizer_h_ssse3_generic_uint8_16<uint16_t, true>;
					else return resizer_h_ssse3_generic_uint8_16<uint16_t, false>;
				}
			}
		}
		else
		{
			if (bits_per_pixel<16) return resize_h_c_planar_u16<true>;
			else return resize_h_c_planar_u16<false>;
		}
	}
	else
	{ //if (pixelsize == 4)
		if (Enable_SSSE3)
		{
#ifdef AVX512_BUILD_POSSIBLE
			if (Enable_AVX512_Base)
			{
				// up to 4 coeffs it can be highly optimized with transposes, gather/permutex choice
				if (program->filter_size_real<=4)
				{
					if (!program->resize_h_planar_gather_permutex_vstripe_check(16 /*iSamplesInTheGroup*/, 32 /*permutex_index_diff_limit*/, 4 /*kernel_size*/))
						return resize_h_planar_float_avx512_permutex_vstripe_ks4;

					return resize_h_planar_float_avx512_transpose_vstripe_ks4;
				}
				// up to 8 coeffs it can be highly optimized with transposes, gather/permutex choice
				if (program->filter_size_real<=8)
				{
					// first check 16 pixels per cycle version, probably resize_h_planar_float_avx512_permutex_vstripe_2s8_ks8 is faster,
					// if not possible, then 8 pixels per cycle
					if (program->resize_h_planar_gather_permutex_vstripe_check(16/*iSamplesInTheGroup*/, 32/*permutex_index_diff_limit*/, 8/*kernel_size*/))
					{
						// 16 pixels per cycle version of permutex was not possible, try 2x8 version
						if (!program->resize_h_planar_gather_permutex_vstripe_check(8/*iSamplesInTheGroup*/, 32/*permutex_index_diff_limit*/, 8/*kernel_size*/))
							return resize_h_planar_float_avx512_permutex_vstripe_2s8_ks8; // 2x8 output version: better than transpose and generic

						return resize_h_planar_float_avx512_transpose_vstripe_ks8;
						// Speed ranking fps, just to have a clue, higher is better.
						// resize_h_planar_float_avx512_permutex_vstripe_2s8_ks8:        3482
						// resize_h_planar_float_avx512_transpose_vstripe_ks8:           3186
						// generic resizer_h_avx512_generic_float_pix16_sub4_ks_4_8_16:  2772
					}
					// Speed ranking fps, just to have a clue, higher is better.
					// resize_h_planar_float_avx512_permutex_vstripe_2s8_ks8:  2040 2390 1221
					// resize_h_planar_float_avx512_permutex_vstripe_ks8:      2847 3236 1775					
					return resize_h_planar_float_avx512_permutex_vstripe_ks8;
				}
				// up to 16 coeffs it can be highly optimized with transposes, gather/permutex choice
				if (program->filter_size_real<=16)
				{
					// Dispatcher for float ks16 (filter_size_real 9..16).
					//
					// check(N, 32, ks) returns TRUE when N consecutive output pixels' source span
					// EXCEEDS 32 floats (two ZMMs), making _mm512_permutex2var_ps unusable for that
					// group size. FALSE means the group fits and permutex is valid.
					//
					// Strategy: try the widest feasible group first (best parallelism), fall back
					// to progressively narrower groups, then to generic if none fit.
					//
					//   check(16)=false → ks16:   all 16-px groups fit in 32 sources  (mild downscale / upscale)
					//   check(16)=true,
					//     check(8)=false → 2s8:   16-px groups too wide, but 8-px groups fit  (moderate downscale)
					//     check(8)=true,
					//       check(4)=false → 4s4: even 8-px groups too wide, but 4-px groups fit (heavy downscale)
					//       check(4)=true → generic: even 4-px groups too wide (very heavy downscale)
					//
					// Note: 4s4_ks16 is benchmarked SLOWER than generic in its applicable range because
					// at such heavy downscale ratios the source taps are nearly consecutive in memory,
					// so the generic's sequential-load FMA tree outperforms 4x permutex2var + 3x blend
					// (112 port-5 ops vs generic's streaming loads). Kept for possible future use.
					if (program->resize_h_planar_gather_permutex_vstripe_check(16/*iSamplesInTheGroup*/, 32/*permutex_index_diff_limit*/, 16/*kernel_size*/))
					{
						// 16-px groups are too wide for permutex2var_ps — ks16 cannot be used.
						if (!program->resize_h_planar_gather_permutex_vstripe_check(8/*iSamplesInTheGroup*/, 32/*permutex_index_diff_limit*/, 16/*kernel_size*/))
						{
							// 8-px groups fit: use 2s8_ks16 (2 independent groups of 8, each in a 32-float window).
							// generic resizer_h_avx512_generic_float_pix16_sub4_ks_4_8_16: 2650 fps
							// 2s8: 3392 fps
							if (!resize_prepare_coeffs_AVX512_float_H(program))
							{
								program->FreeData();
								env->ThrowError("Error within resize_prepare_coeffs_AVX512_float_H");
							}
							return resize_h_planar_float_avx512_permutex_vstripe_2s8_ks16;
						}
						// 8-px groups are also too wide.
						// Even 4-px groups too wide (or 4s4 disabled): fall back to generic.
						return resizer_h_avx512_generic_float_pix16_sub4_ks_4_8_16;
					}
					// 16-px groups fit: use ks16 (single source group, best case).
					// ks16: 5500 fps (reference), generic: 2650 fps
					if (!resize_prepare_coeffs_AVX512_float_H(program))
					{
						program->FreeData();
						env->ThrowError("Error within resize_prepare_coeffs_AVX512_float_H");
					}
					return resize_h_planar_float_avx512_permutex_vstripe_ks16;
				}

				return resizer_h_avx512_generic_float_pix16_sub4_ks_4_8_16;
				// other candidates were tested:
				// return resizer_h_avx512_generic_float_pix8_sub8_ks16;
				// return resizer_h_avx512_generic_float_pix16_sub16_ks8;
				// return resizer_h_avx512_generic_float_pix32_sub8_ks8;
				// return resizer_h_avx2_generic_float_pix8_sub2; // like AVX2 version
				// return resizer_h_avx512_generic_float_pix8_sub2; // like AVX2 version
				// return resizer_h_avx512_generic_float_pix8_sub4_ks8;
				// return resizer_h_avx512_generic_float_pix16_sub4_ks4;
				// return resizer_h_avx512_generic_float_pix16_sub4_ks8;
				// return resizer_h_avx2_generic_float;
			}
			else
#endif
			{
#ifdef AVX2_BUILD_POSSIBLE
				if (Enable_AVX2) //return resizer_h_avx2_generic_float;
				{
					// up to 4 coeffs it can be highly optimized with transposes, gather/permutex choice
					if (program->filter_size_real<=4)
					{
						if (program->resize_h_planar_gather_permutex_vstripe_check(8 /*iSamplesInTheGroup*/,8 /*permutex_index_diff_limit*/,4 /*kernel_size*/))
						{
							 switch (program->filter_size_real)
							 {
								 case 1 : return resize_h_planar_float_avx2_transpose_vstripe_ks4<1>; break;
								 case 2 : return resize_h_planar_float_avx2_transpose_vstripe_ks4<2>; break;
								 case 3 : return resize_h_planar_float_avx2_transpose_vstripe_ks4<3>; break;
								 case 4 : return resize_h_planar_float_avx2_transpose_vstripe_ks4<0>; break;
								 default : break;
							 }
						}
						return resize_h_planar_float_avx2_permutex_vstripe_ks4;
					}
					
					return resizer_h_avx2_generic_float_pix16_sub4_ks_4_8_16; // new generic, like avx512 version
				}
				else
#endif		
				{
					switch (program->filter_size_real)
					{
						case 1 : return resize_h_planar_float_sse_transpose_vstripe_ks4<1>; break;
						case 2 : return resize_h_planar_float_sse_transpose_vstripe_ks4<2>; break;
						case 3 : return resize_h_planar_float_sse_transpose_vstripe_ks4<3>; break;
						case 4 : return resize_h_planar_float_sse_transpose_vstripe_ks4<0>; break;
						default : return resizer_h_ssse3_generic_float; break;
					}
				}
			}
		}
		else return resize_h_c_planar_f;
	}
}


void FilteredResizeH::FreeData(void) 
{
	mydelete(resampling_program_luma);
	mydelete(resampling_program_chroma);
}

FilteredResizeH::~FilteredResizeH(void)
{
	if (threads_number>1) poolInterface->RemoveUserId(UserId);
	FreeData();
	if (threads>1) poolInterface->DeAllocateAllThreads(true);
}


/***************************************
 ***** Filtered Resize - Vertical ******
 ***************************************/


FilteredResizeV::FilteredResizeV( PClip _child, double subrange_top, double subrange_height, int target_height,
	uint8_t _threads,bool _sleep,int range_mode,bool desample,int accuracy,int ChromaS,uint8_t ShiftC, bool negativePrefetch,
	bool _avsp, bool preserve_center, ChromaLocation_e chroma_placement,
	bool ResizeH, ResamplingFunction* func, IScriptEnvironment* env, int float16_out)
  : GenericVideoFilter(_child),
    resampling_program_luma(nullptr), resampling_program_chroma(nullptr),resampling_program_chroma_planeV(nullptr),
	sleep(_sleep),threads(_threads),avsp(_avsp)
{
	int16_t i;

    pixelsize = (uint8_t)vi.ComponentSize(); // AVS16
	grey = vi.IsY();
	bits_per_pixel = (uint8_t)vi.BitsPerComponent();
	SetupFloat16(vi,float16_out,half_in,half_out,pixelsize,bits_per_pixel,env);
	isRGBPfamily = vi.IsPlanarRGB() || vi.IsPlanarRGBA();
	isAlphaChannel = vi.IsYUVA() || vi.IsPlanarRGBA();
	mode_YUY2 = vi.IsYUY2();

  Enable_MMX = (env->GetCPUFlags() & CPUF_MMX)!=0;
  Enable_SSE2 = (env->GetCPUFlags() & CPUF_SSE2)!=0;
  Enable_SSE3 = (env->GetCPUFlags() & CPUF_SSE3)!=0;
  Enable_SSSE3 = (env->GetCPUFlags() & CPUF_SSSE3)!=0;
  Enable_SSE4_1 = (env->GetCPUFlags() & CPUF_SSE4_1)!=0;
  Enable_AVX2 = false;
  Enable_F16C = false;
  Enable_AVX512_Base = false;
  Enable_AVX512_Fast = false;
#ifdef AVX2_BUILD_POSSIBLE
  Enable_AVX2 = avsp && ((env->GetCPUFlags() & CPUF_AVX2)!=0);
  Enable_F16C = avsp && ((env->GetCPUFlags() & CPUF_F16C)!=0);
#endif
#ifdef AVX512_BUILD_POSSIBLE
  Enable_AVX512_Base = avsp && ((env->GetCPUFlags() & CPUF_AVX512_BASE)!=0);
  Enable_AVX512_Fast = avsp && ((env->GetCPUFlags() & CPUF_AVX512_FAST)!=0);
#endif

  double center_pos_v_luma;
  double center_pos_v_chroma;
  GetCenterShiftForResizers(center_pos_v_luma, center_pos_v_chroma, preserve_center, chroma_placement, vi, ResizeH); // False for vertical
  // 3.7.4- parameter, old Avisynth behavior: 0.5, 0.5
  double center_pos_v_luma_unused; // just for having a valid parameter
  double center_pos_v_chroma_planeV;
  GetCenterShiftForResizers(center_pos_v_luma_unused, center_pos_v_chroma_planeV, preserve_center, chroma_placement, vi, ResizeH /* False for vertical */, true /* V plane */);
  
  Chroma_PlaneV=(center_pos_v_chroma_planeV!=center_pos_v_chroma);

	if ((range_mode!=1) && (range_mode!=4))
	{
		if (vi.IsYUV())
		{
			plane_range[0]=2;
			plane_range[1]=3;
			plane_range[2]=3;
		}
		else
		{
			if (grey)
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=(range_mode==0) ? 2 : range_mode;
			}
			else
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=1;
			}
		}
	}
	else
	{
		if (vi.IsRGB()) range_mode=1;

		for (uint8_t i=0; i<3; i++)
			plane_range[i]=range_mode;
	}
	plane_range[3]=1;
	
    ResampleV_MT=StaticThreadpoolV;
	
	for (i=0; i<MAX_MT_THREADS; i++)
	{
		MT_Thread[i].pClass=this;
		MT_Thread[i].f_process=0;
		MT_Thread[i].thread_Id=(uint8_t)i;
		MT_Thread[i].pFunc=ResampleV_MT;
	}
	UserId=0;
	
	const int shift_w = (!grey && vi.IsPlanar() && !isRGBPfamily) ? vi.GetPlaneWidthSubsampling(PLANAR_U) : 0;
	const int shift_h = (!grey && vi.IsPlanar() && !isRGBPfamily) ? vi.GetPlaneHeightSubsampling(PLANAR_U) : 0;

	const int work_width = vi.IsPlanar() ? vi.width : vi.BytesFromPixels(vi.width)/pixelsize;

  // Create resampling program and pitch table
  int SizeV;

  if (ShiftC==0) ShiftC=shift_h;
																																						
  if (desample) resampling_program_luma  = func->GetDesamplingProgram(target_height, subrange_top, subrange_height, vi.height, bits_per_pixel,
	  center_pos_v_luma, center_pos_v_luma, // for resizing it's the same for source and dest
	  accuracy, ChromaS, ShiftC, SizeV, env);
  else
  {
	  resampling_program_luma  = func->GetResamplingProgram(vi.height, subrange_top, subrange_height, target_height, bits_per_pixel,
		  center_pos_v_luma, center_pos_v_luma, // for resizing it's the same for source and dest
		  env);
	  SizeV=target_height;
  }

  if (resampling_program_luma==nullptr)
  {
	  FreeData();
	  if (threads>1) poolInterface->DeAllocateAllThreads(true);
	  if (desample) env->ThrowError("ResizeVMT: Error while GetDesamplingProgram for luma!");
	  else env->ThrowError("ResizeVMT: Error while GetResamplingProgram for luma!");
  }

  if (desample && ((SizeV>vi.height) || (SizeV==-1)))
  {
	  FreeData();
	  if (threads>1) poolInterface->DeAllocateAllThreads(true);
	  if (SizeV>vi.height) env->ThrowError("ResizeVMT: Desampling can only downscale!");
	  else env->ThrowError("ResizeVMT: Matrix can't be reversed!");
  }

  if (vi.IsPlanar() && !grey && !isRGBPfamily)
  {
    const int div   = 1 << shift_h;

	if (desample)
	{
		int SizeOut;

	    resampling_program_chroma = func->GetDesamplingProgram(
			target_height  >> shift_h,
			subrange_top    / div,
			subrange_height / div,
			vi.height  >> shift_h,
			bits_per_pixel,
			center_pos_v_chroma, center_pos_v_chroma, // for resizing it's the same for source and dest
			accuracy,SizeV,shift_h,SizeOut,
			env);
		if (SizeOut==-1)
		{
			FreeData();
			if (threads>1) poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeVMT: Matrix can't be reversed!");
		}
		
		if (Chroma_PlaneV)
		{
			resampling_program_chroma_planeV = func->GetDesamplingProgram(
				target_height  >> shift_h,
				subrange_top    / div,
				subrange_height / div,
				vi.height  >> shift_h,
				bits_per_pixel,
				center_pos_v_chroma_planeV, center_pos_v_chroma_planeV,
				accuracy,SizeV,shift_h,SizeOut,
				env);
			if (SizeOut==-1)
			{
				FreeData();
				if (threads>1) poolInterface->DeAllocateAllThreads(true);
				env->ThrowError("ResizeVMT: Matrix can't be reversed!");
			}	
		}
		else resampling_program_chroma_planeV=resampling_program_chroma;
	}
	else
	{
	    resampling_program_chroma = func->GetResamplingProgram(
			vi.height      >> shift_h,
			subrange_top    / div,
			subrange_height / div,
			target_height  >> shift_h,
			bits_per_pixel,
			center_pos_v_chroma, center_pos_v_chroma, // for resizing it's the same for source and dest
			env);
									  
		// "dv": V is sited on a different row than U, needs its own program.
		// Same filter and size, so resampler_chroma is used for it as well; GetResampler prepares its coeffs.
		if (Chroma_PlaneV)
		{
			resampling_program_chroma_planeV = func->GetResamplingProgram(
				vi.height >> shift_h,
				subrange_top / div,
				subrange_height / div,
				target_height >> shift_h,
				bits_per_pixel,
				center_pos_v_chroma_planeV, center_pos_v_chroma_planeV,
				env);
		}
		else resampling_program_chroma_planeV=resampling_program_chroma;

	}
	if ((resampling_program_chroma==nullptr) || (Chroma_PlaneV && (resampling_program_chroma_planeV==nullptr))) 
	{
		FreeData();
		if (threads>1) poolInterface->DeAllocateAllThreads(true);
		if (desample) env->ThrowError("ResizeVMT: Error while GetDesamplingProgram for chroma!");
		else env->ThrowError("ResizeVMT: Error while GetResamplingProgram for chroma!");
	}

	const int h_UV=vi.height >> shift_h;

	resize_prepare_coeffs(resampling_program_chroma,env,8);
	// for SIMD friendliness and more: consolidate the kernel_size vs filter_size at the end.
	// See comments at FilteredResizeH::GetResampler
	if (half_in || half_out)
	{
		resampler_chroma_aligned = GetResamplerFloat16(half_in,half_out,resampling_program_chroma,env);
		resampler_chroma_unaligned = resampler_chroma_aligned;
	}
	else
	{
		resampler_chroma_aligned = GetResampler(true,resampling_program_chroma,env);
		resampler_chroma_unaligned = GetResampler(false,resampling_program_chroma,env);
	}
	
	if (Chroma_PlaneV) resize_prepare_coeffs(resampling_program_chroma_planeV,env,8);
  }

  resize_prepare_coeffs(resampling_program_luma,env,8);
  // for SIMD friendliness and more: consolidate the kernel_size vs filter_size at the end.
  // See comments at FilteredResizeH::GetResampler
  if (half_in || half_out)
  {
		resampler_luma_aligned = GetResamplerFloat16(half_in,half_out,resampling_program_luma,env);
		resampler_luma_unaligned = resampler_luma_aligned;
  }
  else
  {
	resampler_luma_aligned   = GetResampler(true,resampling_program_luma,env);
	resampler_luma_unaligned = GetResampler(false,resampling_program_luma,env);
  }

  if (SizeV<32) threads_number=1;
  else threads_number=threads;

  threads_number=CreateMTData(threads_number,work_width,vi.height,work_width,SizeV,shift_w,shift_h);

	if (threads_number>1)
	{
		if (!poolInterface->GetUserId(UserId))
		{
			FreeData();
			poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeVMT: Error with the TheadPool while getting UserId!");
		}
		if (!poolInterface->EnableAllowSeveral(UserId))
		{
			FreeData();
			poolInterface->DeAllocateAllThreads(true);
			env->ThrowError("ResizeVMT: Error with the TheadPool while allowing multiple request on UserId!");
		}
		if (negativePrefetch)
		{
			if (!poolInterface->DisableWaitonRequest(UserId))
			{
				FreeData();
				poolInterface->DeAllocateAllThreads(true);
				env->ThrowError("ResizeVMT: Error with the TheadPool while disabling wait on request on UserId!");
			}
		}
	}

	has_at_least_v8=true;
	try { env->CheckVersion(8); } catch (const AvisynthError&) { has_at_least_v8=false; }

  // Change target video info size
  vi.height = SizeV;
  SetFloat16OutputFormat(vi,half_in,half_out);
}


int __stdcall FilteredResizeV::SetCacheHints(int cachehints,int frame_range)
{
  switch (cachehints)
  {
  case CACHE_GET_MTMODE :
    return MT_NICE_FILTER;
  default :
    return 0;
  }
}


uint8_t FilteredResizeV::CreateMTData(uint8_t max_threads,int32_t src_size_x,int32_t src_size_y,int32_t dst_size_x,int32_t dst_size_y,int UV_w,int UV_h)
{
	if ((max_threads<=1) || (max_threads>threads_number))
	{
		MT_Data[0].top=true;
		MT_Data[0].bottom=true;
		MT_Data[0].src_Y_h_min=0;
		MT_Data[0].dst_Y_h_min=0;
		MT_Data[0].src_Y_h_max=src_size_y;
		MT_Data[0].dst_Y_h_max=dst_size_y;
		MT_Data[0].src_UV_h_min=0;
		MT_Data[0].dst_UV_h_min=0;
		if (UV_h>0)
		{
			MT_Data[0].src_UV_h_max=src_size_y >> UV_h;
			MT_Data[0].dst_UV_h_max=dst_size_y >> UV_h;
		}
		else
		{
			MT_Data[0].src_UV_h_max=src_size_y;
			MT_Data[0].dst_UV_h_max=dst_size_y;
		}
		MT_Data[0].src_Y_w=src_size_x;
		MT_Data[0].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[0].src_UV_w=src_size_x >> UV_w;
			MT_Data[0].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[0].src_UV_w=src_size_x;
			MT_Data[0].dst_UV_w=dst_size_x;
		}
		return(1);
	}

	int32_t _y_min,_dh;
	int32_t src_dh_Y,dst_dh_Y;
	int32_t h_y;
	uint8_t max_src=1,max_dst=1,max;

	dst_dh_Y=(dst_size_y+(uint32_t)max_threads-1)/(uint32_t)max_threads;
	if (dst_dh_Y<16) dst_dh_Y=16;
	if ((dst_dh_Y & 3)!=0) dst_dh_Y=((dst_dh_Y+3) >> 2) << 2;

	if (src_size_y==dst_size_y) src_dh_Y=dst_dh_Y;
	else
	{
		src_dh_Y=(src_size_y+(uint32_t)max_threads-1)/(uint32_t)max_threads;
		if (src_dh_Y<16) src_dh_Y=16;
		if ((src_dh_Y & 3)!=0) src_dh_Y=((src_dh_Y+3) >> 2) << 2;
	}

	_y_min=src_size_y;
	_dh=src_dh_Y;
	h_y=_dh;
	while (h_y<(_y_min-16))
	{
		max_src++;
		h_y+=_dh;
	}

	_y_min=dst_size_y;
	_dh=dst_dh_Y;
	h_y=_dh;
	while (h_y<(_y_min-16))
	{
		max_dst++;
		h_y+=_dh;
	}

	// max=(max_src<max_dst) ? max_src:max_dst;
	// Split is made on dst size
	max = max_dst;

	if (max==1)
	{
		MT_Data[0].top=true;
		MT_Data[0].bottom=true;
		MT_Data[0].src_Y_h_min=0;
		MT_Data[0].dst_Y_h_min=0;
		MT_Data[0].src_Y_h_max=src_size_y;
		MT_Data[0].dst_Y_h_max=dst_size_y;
		MT_Data[0].src_UV_h_min=0;
		MT_Data[0].dst_UV_h_min=0;
		if (UV_h>0)
		{
			MT_Data[0].src_UV_h_max=src_size_y >> UV_h;
			MT_Data[0].dst_UV_h_max=dst_size_y >> UV_h;
		}
		else
		{
			MT_Data[0].src_UV_h_max=src_size_y;
			MT_Data[0].dst_UV_h_max=dst_size_y;
		}
		MT_Data[0].src_Y_w=src_size_x;
		MT_Data[0].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[0].src_UV_w=src_size_x >> UV_w;
			MT_Data[0].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[0].src_UV_w=src_size_x;
			MT_Data[0].dst_UV_w=dst_size_x;
		}
		return(1);
	}


	// Rebalance thread partitions to reduce the size difference
	// between the last partition and the others.
	int32_t tab_src_dh_Y[MAX_MT_THREADS],tab_dst_dh_Y[MAX_MT_THREADS];
	int32_t tab_src_dh_UV[MAX_MT_THREADS],tab_dst_dh_UV[MAX_MT_THREADS];
	int32_t current_dh;
	uint8_t current_i;

	for (uint8_t i=0; i<(max-1); i++)
	{
		tab_src_dh_Y[i]=src_dh_Y;
		tab_dst_dh_Y[i]=dst_dh_Y;		
	}
	tab_src_dh_Y[max-1]=src_size_y-(max-1)*src_dh_Y;
	tab_dst_dh_Y[max-1]=dst_size_y-(max-1)*dst_dh_Y;
	
	current_i=max-2;
	current_dh=src_dh_Y;
	while (tab_src_dh_Y[max-1]>(current_dh+4))
	{
		tab_src_dh_Y[max-1]-=4;
		tab_src_dh_Y[current_i]+=4;
		if (current_i==0)
		{
			current_i=max-2;
			current_dh+=4;
		}
		else current_i--;
	}
	current_i=max-2;
	current_dh=dst_dh_Y;
	while (tab_dst_dh_Y[max-1]>(current_dh+4))
	{
		tab_dst_dh_Y[max-1]-=4;
		tab_dst_dh_Y[current_i]+=4;
		if (current_i==0)
		{
			current_i=max-2;
			current_dh+=4;
		}
		else current_i--;
	}

	if (UV_h>0)
	{
		for (uint8_t i=0; i<max; i++)
		{
			tab_src_dh_UV[i]=tab_src_dh_Y[i]>>UV_h;
			tab_dst_dh_UV[i]=tab_dst_dh_Y[i]>>UV_h;
		}
	}
	else
	{
		for (uint8_t i=0; i<max; i++)
		{
			tab_src_dh_UV[i]=tab_src_dh_Y[i];
			tab_dst_dh_UV[i]=tab_dst_dh_Y[i];
		}
	}

	MT_Data[0].top=true;
	MT_Data[0].bottom=false;
	MT_Data[0].src_Y_h_min=0;
	MT_Data[0].src_Y_h_max=tab_src_dh_Y[0];
	MT_Data[0].dst_Y_h_min=0;
	MT_Data[0].dst_Y_h_max=tab_dst_dh_Y[0];
	MT_Data[0].src_UV_h_min=0;
	MT_Data[0].src_UV_h_max=tab_src_dh_UV[0];
	MT_Data[0].dst_UV_h_min=0;
	MT_Data[0].dst_UV_h_max=tab_dst_dh_UV[0];
	
	for (uint8_t i=1; i<max; i++)
	{
		MT_Data[i].top=false;
		MT_Data[i].bottom=false;
		MT_Data[i].src_Y_h_min=MT_Data[i-1].src_Y_h_max;
		MT_Data[i].src_Y_h_max=MT_Data[i].src_Y_h_min+tab_src_dh_Y[i];
		MT_Data[i].dst_Y_h_min=MT_Data[i-1].dst_Y_h_max;
		MT_Data[i].dst_Y_h_max=MT_Data[i].dst_Y_h_min+tab_dst_dh_Y[i];
		MT_Data[i].src_UV_h_min=MT_Data[i-1].src_UV_h_max;
		MT_Data[i].src_UV_h_max=MT_Data[i].src_UV_h_min+tab_src_dh_UV[i];
		MT_Data[i].dst_UV_h_min=MT_Data[i-1].dst_UV_h_max;
		MT_Data[i].dst_UV_h_max=MT_Data[i].dst_UV_h_min+tab_dst_dh_UV[i];	
	}
	MT_Data[max-1].bottom=true;

	for (uint8_t i=0; i<max; i++)
	{
		MT_Data[i].src_Y_w=src_size_x;
		MT_Data[i].dst_Y_w=dst_size_x;
		if (UV_w>0)
		{
			MT_Data[i].src_UV_w=src_size_x >> UV_w;
			MT_Data[i].dst_UV_w=dst_size_x >> UV_w;
		}
		else
		{
			MT_Data[i].src_UV_w=src_size_x;
			MT_Data[i].dst_UV_w=dst_size_x;
		}
	}

	return(max);
}


void FilteredResizeV::ResamplerY_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (MT_DataGF->aligned1)
		resampler_luma_aligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
}


void FilteredResizeV::ResamplerYUV_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (MT_DataGF->aligned1)
		resampler_luma_aligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	if (MT_DataGF->aligned2)
		resampler_chroma_aligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[1],mode_YUY2);
	else
		resampler_chroma_unaligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[1],mode_YUY2);
	if (MT_DataGF->aligned3)
		resampler_chroma_aligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chromaV,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[2],mode_YUY2);
	else
		resampler_chroma_unaligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chromaV,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[2],mode_YUY2);
}


void FilteredResizeV::ResamplerYUVA_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (MT_DataGF->aligned1)
		resampler_luma_aligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	if (MT_DataGF->aligned2)
		resampler_chroma_aligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[1],mode_YUY2);
	else
		resampler_chroma_unaligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_chroma,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[1],mode_YUY2);
	if (MT_DataGF->aligned3)
		resampler_chroma_aligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chromaV,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[2],mode_YUY2);
	else
		resampler_chroma_unaligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_chromaV,MT_DataGF->src_UV_w,bits_per_pixel,MT_DataGF->dst_UV_h_min,MT_DataGF->dst_UV_h_max,
			plane_range[2],mode_YUY2);
	if (MT_DataGF->aligned4)
		resampler_luma_aligned(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[3],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[3],mode_YUY2);
}


void FilteredResizeV::ResamplerRGB_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (MT_DataGF->aligned1)
		resampler_luma_aligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	if (MT_DataGF->aligned2)
		resampler_luma_aligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[1],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[1],mode_YUY2);
	if (MT_DataGF->aligned3)
		resampler_luma_aligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[2],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[2],mode_YUY2);
}


void FilteredResizeV::ResamplerRGBA_MT(MT_Data_Info_ResampleMT *MT_DataGF)
{
	if (MT_DataGF->aligned1)
		resampler_luma_aligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst1,MT_DataGF->src1,MT_DataGF->dst_pitch1,MT_DataGF->src_pitch1,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[0],mode_YUY2);
	if (MT_DataGF->aligned2)
		resampler_luma_aligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[1],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst2,MT_DataGF->src2,MT_DataGF->dst_pitch2,MT_DataGF->src_pitch2,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[1],mode_YUY2);
	if (MT_DataGF->aligned3)
		resampler_luma_aligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[2],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst3,MT_DataGF->src3,MT_DataGF->dst_pitch3,MT_DataGF->src_pitch3,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[2],mode_YUY2);
	if (MT_DataGF->aligned4)
		resampler_luma_aligned(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[3],mode_YUY2);
	else
		resampler_luma_unaligned(MT_DataGF->dst4,MT_DataGF->src4,MT_DataGF->dst_pitch4,MT_DataGF->src_pitch4,
			MT_DataGF->resampling_program_luma,MT_DataGF->src_Y_w,bits_per_pixel,MT_DataGF->dst_Y_h_min,MT_DataGF->dst_Y_h_max,
			plane_range[3],mode_YUY2);
}


void FilteredResizeV::StaticThreadpoolV(void *ptr)
{
	Public_MT_Data_Thread *data=(Public_MT_Data_Thread *)ptr;
	FilteredResizeV *ptrClass=(FilteredResizeV *)data->pClass;
	MT_Data_Info_ResampleMT *MT_DataGF=((MT_Data_Info_ResampleMT *)data->pData)+data->thread_Id;
	
	switch(data->f_process)
	{
		case 1 : ptrClass->ResamplerY_MT(MT_DataGF);
			break;
		case 2 : ptrClass->ResamplerYUV_MT(MT_DataGF);
			break;
		case 3 : ptrClass->ResamplerYUVA_MT(MT_DataGF);
			break;
		case 4 : ptrClass->ResamplerRGB_MT(MT_DataGF);
			break;
		case 5 : ptrClass->ResamplerRGBA_MT(MT_DataGF);
			break;
		default : break;
	}
}


PVideoFrame __stdcall FilteredResizeV::GetFrame(int n, IScriptEnvironment* env)
{
  PVideoFrame src = child->GetFrame(n, env);
  PVideoFrame dst = (has_at_least_v8)?env->NewVideoFrameP(vi,&src):env->NewVideoFrame(vi,64);
  
  const int src_pitch_1 = src->GetPitch();
  const int dst_pitch_1 = dst->GetPitch();
  const BYTE *srcp_1 = src->GetReadPtr();
        BYTE *dstp_1 = dst->GetWritePtr();

	const int src_pitch_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetPitch(PLANAR_U) : (isRGBPfamily) ? src->GetPitch(PLANAR_B) : 0;
	const int dst_pitch_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetPitch(PLANAR_U) : (isRGBPfamily) ? dst->GetPitch(PLANAR_B) : 0;
	const BYTE *srcp_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetReadPtr(PLANAR_U) : (isRGBPfamily) ? src->GetReadPtr(PLANAR_B) : nullptr;
	BYTE *dstp_2 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetWritePtr(PLANAR_U) : (isRGBPfamily) ? dst->GetWritePtr(PLANAR_B) : nullptr;

	const int src_pitch_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetPitch(PLANAR_V) : (isRGBPfamily) ? src->GetPitch(PLANAR_R) : 0;
	const int dst_pitch_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetPitch(PLANAR_V) : (isRGBPfamily) ? dst->GetPitch(PLANAR_R) : 0;
	const BYTE *srcp_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? src->GetReadPtr(PLANAR_V) : (isRGBPfamily) ? src->GetReadPtr(PLANAR_R) : nullptr;
	BYTE *dstp_3 = (!grey && vi.IsPlanar() && !isRGBPfamily) ? dst->GetWritePtr(PLANAR_V) : (isRGBPfamily) ? dst->GetWritePtr(PLANAR_R) : nullptr;
	
	const int src_pitch_4 = (isAlphaChannel) ? src->GetPitch(PLANAR_A) : 0;
	const int dst_pitch_4 = (isAlphaChannel) ? dst->GetPitch(PLANAR_A) : 0;
	const BYTE *srcp_4 = (isAlphaChannel) ? src->GetReadPtr(PLANAR_A) : nullptr;
	BYTE *dstp_4 = (isAlphaChannel) ? dst->GetWritePtr(PLANAR_A) : nullptr;  

	Public_MT_Data_Thread MT_ThreadGF[MAX_MT_THREADS];
	MT_Data_Info_ResampleMT MT_DataGF[MAX_MT_THREADS];

  memcpy(MT_ThreadGF,MT_Thread,sizeof(MT_Thread));
  memcpy(MT_DataGF,MT_Data,sizeof(MT_Data));

  for(uint8_t i=0; i<threads_number; i++)
	MT_ThreadGF[i].pData=(void *)MT_DataGF;

  int8_t idxPool=-1;

  if (threads_number>1)
  {
	if ((!poolInterface->RequestThreadPool(UserId,idxPool,threads_number,MT_ThreadGF)) || (idxPool==-1))
		env->ThrowError("ResizeVMT: Error with the TheadPool while requesting threadpool!");
  }

	for(uint8_t i=0; i<threads_number; i++)
	{		
		MT_DataGF[i].src1=srcp_1;
		MT_DataGF[i].src2=srcp_2;
		MT_DataGF[i].src3=srcp_3;
		MT_DataGF[i].src4=srcp_4;
		MT_DataGF[i].src_pitch1=src_pitch_1;
		MT_DataGF[i].src_pitch2=src_pitch_2;
		MT_DataGF[i].src_pitch3=src_pitch_3;
		MT_DataGF[i].src_pitch4=src_pitch_4;
		MT_DataGF[i].dst1=dstp_1+(MT_Data[i].dst_Y_h_min*dst_pitch_1);
		MT_DataGF[i].dst2=dstp_2+(MT_Data[i].dst_UV_h_min*dst_pitch_2);
		MT_DataGF[i].dst3=dstp_3+(MT_Data[i].dst_UV_h_min*dst_pitch_3);
		MT_DataGF[i].dst4=dstp_4+(MT_Data[i].dst_Y_h_min*dst_pitch_4);
		MT_DataGF[i].dst_pitch1=dst_pitch_1;
		MT_DataGF[i].dst_pitch2=dst_pitch_2;
		MT_DataGF[i].dst_pitch3=dst_pitch_3;
		MT_DataGF[i].dst_pitch4=dst_pitch_4;

		if (
			(!Enable_AVX2 && Enable_SSE2 && IsPtrAligned(srcp_1,16) && ((src_pitch_1 & 15) == 0)) ||
			(!(Enable_AVX512_Base || Enable_AVX512_Fast) &&  Enable_AVX2 && IsPtrAligned(srcp_1,32) && ((src_pitch_1 & 31) == 0)) ||
			((Enable_AVX512_Base || Enable_AVX512_Fast) && IsPtrAligned(srcp_1,64) && ((src_pitch_1 & 63) == 0))
			) MT_DataGF[i].aligned1=true;
		else MT_DataGF[i].aligned1=false;
		if (
			(!Enable_AVX2 && Enable_SSE2 && IsPtrAligned(srcp_2,16) && ((src_pitch_2 & 15) == 0)) ||
			(!(Enable_AVX512_Base || Enable_AVX512_Fast) &&  Enable_AVX2 && IsPtrAligned(srcp_2,32) && ((src_pitch_2 & 31) == 0)) ||
			((Enable_AVX512_Base || Enable_AVX512_Fast) && IsPtrAligned(srcp_2,64) && ((src_pitch_2 & 63) == 0))
			) MT_DataGF[i].aligned2=true;
		else MT_DataGF[i].aligned2=false;
		if (
			(!Enable_AVX2 && Enable_SSE2 && IsPtrAligned(srcp_3,16) && ((src_pitch_3 & 15) == 0)) ||
			(!(Enable_AVX512_Base || Enable_AVX512_Fast) &&  Enable_AVX2 && IsPtrAligned(srcp_3,32) && ((src_pitch_3 & 31) == 0)) ||
			((Enable_AVX512_Base || Enable_AVX512_Fast) && IsPtrAligned(srcp_3,64) && ((src_pitch_3 & 63) == 0))
			) MT_DataGF[i].aligned3=true;
		else MT_DataGF[i].aligned3=false;
		if (
			(!Enable_AVX2 && Enable_SSE2 && IsPtrAligned(srcp_4,16) && ((src_pitch_4 & 15) == 0)) ||
			(!(Enable_AVX512_Base || Enable_AVX512_Fast) &&  Enable_AVX2 && IsPtrAligned(srcp_4,32) && ((src_pitch_4 & 31) == 0)) ||
			((Enable_AVX512_Base || Enable_AVX512_Fast) && IsPtrAligned(srcp_4,64) && ((src_pitch_4 & 63) == 0))
			) MT_DataGF[i].aligned4=true;
		else MT_DataGF[i].aligned4=false;
		
		MT_DataGF[i].resampling_program_luma=resampling_program_luma;
		MT_DataGF[i].resampling_program_chroma=resampling_program_chroma;
		MT_DataGF[i].resampling_program_chromaV=resampling_program_chroma_planeV;
	}


	uint8_t f_proc=1; // Default
		
	if (grey) f_proc=1;
	else
	{
		if (vi.IsPlanar() && !isRGBPfamily) f_proc=(isAlphaChannel) ? 3:2;
		else
		{
			if (isRGBPfamily) f_proc=(isAlphaChannel) ? 5:4;
		}
	}

	if (threads_number>1)
	{
		for(uint8_t i=0; i<threads_number; i++)
			MT_ThreadGF[i].f_process=f_proc;
		if (poolInterface->StartThreads(UserId,idxPool)) poolInterface->WaitThreadsEnd(UserId,idxPool);

		for(uint8_t i=0; i<threads_number; i++)
			MT_ThreadGF[i].f_process=0;

		poolInterface->ReleaseThreadPool(UserId,sleep,idxPool);
	}
	else
	{
		// Do resizing
		switch(f_proc)
		{
			case 1 : ResamplerY_MT(MT_DataGF);
				break;
			case 2 : ResamplerYUV_MT(MT_DataGF);
				break;
			case 3 : ResamplerYUVA_MT(MT_DataGF);
				break;
			case 4 : ResamplerRGB_MT(MT_DataGF);
				break;
			case 5 : ResamplerRGBA_MT(MT_DataGF);
				break;
			default : break;
		}
	}

  return dst;
}


ResamplerV FilteredResizeV::GetResampler(bool aligned, ResamplingProgram* program, IScriptEnvironment* env)
{
	if (program->filter_size_real==1)
	{
		// Fast pointresize
		switch (pixelsize) // AVS16
		{
			case 1 : return resize_v_planar_pointresize<uint8_t>; break;
			case 2 : return resize_v_planar_pointresize<uint16_t>; break;
			default: return resize_v_planar_pointresize<float>; break;
		}
	}
	else
	{
		// Other resizers
		if (pixelsize==1)
		{
			if (aligned && Enable_SSE2)
			{
#ifdef AVX512_BUILD_POSSIBLE
				if (Enable_AVX512_Base) return resize_v_avx512_planar_uint8_t_w_sr;
				else
#endif
				{
#ifdef AVX2_BUILD_POSSIBLE
					if (Enable_AVX2) return resize_v_avx2_planar_uint8_t;
					else
#endif
					{
						return resize_v_sse2_planar;
					}
				}
			}
#ifdef X86_32
			else if (Enable_MMX)
			{
				return resize_v_mmx_planar;
			}
#endif
			else return resize_v_c_planar_u8; // C version
		} 
		else if (pixelsize==2)
		{
			if (aligned && Enable_SSE2)
			{
#ifdef AVX512_BUILD_POSSIBLE
				if (Enable_AVX512_Base)
				{
					if (bits_per_pixel<16) return resize_v_avx512_planar_uint16_t_w_sr<true>;
					else return resize_v_avx512_planar_uint16_t_w_sr<false>;
				}
				else
#endif
				{
#ifdef AVX2_BUILD_POSSIBLE		
					if (Enable_AVX2)
					{
						if (bits_per_pixel<16) return resize_v_avx2_planar_uint16_t<true>;
						else return resize_v_avx2_planar_uint16_t<false>;
					}
					else
#endif			
					{
						if (bits_per_pixel<16) return resize_v_sse2_planar_uint16_t<true>;
						else return resize_v_sse2_planar_uint16_t<false>;
					}
				}
			}
			else
			{
				if (bits_per_pixel<16) return resize_v_c_planar_u16<true>; // C version
				else return resize_v_c_planar_u16<false>;
			}
		}
		else
		{ // if (pixelsize== 4) 
			if (aligned && Enable_SSE2)
			{
#ifdef AVX512_BUILD_POSSIBLE
				// return resize_v_avx512_planar_float; // Old, base version, quicker than avx2 version
				// This one is about equal to avx2 version, but only with clang,
				// it seems that clang is too good and, probably unrolls the old function version
				// out-of-box so much better than MSVC, that it competes with the _w_sr version.
				// With MSVC its no-brainer to use avx512
				if (Enable_AVX512_Base) return resize_v_avx512_planar_float_w_sr;
				else
#endif
				{
#ifdef AVX2_BUILD_POSSIBLE			
					if (Enable_AVX2) return resize_v_avx2_planar_float_w_sr;
					// a memory-optimized version of resize_v_avx2_planar_float
					else
#endif			
					return resize_v_sse2_planar_float;
				}
			}
			else return resize_v_c_planar_f;
		}
	}
}


// 16 bit float source and/or target: the 32 bit float resizers with 16 bit float loads / stores (widened in
// registers, rounded once at the store), chosen as GetResampler chooses the 32 bit float one, so the result is
// the 32 bit float result rounded (the same as ConvertBits(32) - resize - ConvertBits(16.0)) on every CPU.
ResamplerV FilteredResizeV::GetResamplerFloat16(bool half_in, bool half_out, ResamplingProgram* program, IScriptEnvironment* env)
{
  if (program->filter_size_real==1)
  {
    if (half_in && half_out) return resize_v_planar_pointresize<uint16_t>;
    return half_in ? resize_v_planar_pointresize_float16<true> : resize_v_planar_pointresize_float16<false>;
  }

#define AVS_F16_PICK(fn) (half_in ? (half_out ? fn<true, true> : fn<true, false>) : fn<false, true>)

	if (Enable_SSE2)
	{
#ifdef AVX512_BUILD_POSSIBLE
		if (Enable_AVX512_Base) return AVS_F16_PICK(resize_v_avx512_planar_float16_w_sr);
		else
#endif
		{
#ifdef AVX2_BUILD_POSSIBLE
			if (Enable_AVX2 && Enable_F16C) return AVS_F16_PICK(resize_v_avx2_planar_float16_w_sr);
			else
#endif
			{
				return AVS_F16_PICK(resize_v_sse2_planar_float16);
			}
		}
	}
	else
	{
		env->ThrowError("ResampleVMT: Impossible to get a FLOAT16 resampler.");
		return nullptr;
	}
}


void FilteredResizeV::FreeData(void) 
{
	mydelete(resampling_program_luma);
	mydelete(resampling_program_chroma);
	if (Chroma_PlaneV) mydelete(resampling_program_chroma_planeV);
}


FilteredResizeV::~FilteredResizeV(void)
{
	if (threads_number>1) poolInterface->RemoveUserId(UserId);
	FreeData();
	if (threads>1) poolInterface->DeAllocateAllThreads(true);
}


/**********************************************
 *******   Resampling Factory Methods   *******
 **********************************************/

PClip FilteredResizeMT::CreateResizeH(PClip clip, double subrange_left, double subrange_width, int target_width,
                    uint8_t _threads,bool _sleep,int range_mode,bool desample,int accuracy,bool negativePrefetch,
					bool _avsp,bool preserve_center,ChromaLocation_e chroma_placement,
					ResamplingFunction* func,IScriptEnvironment* env,int float16_out)
{
	return new FilteredResizeH(clip, subrange_left, subrange_width, target_width,_threads,_sleep,range_mode,desample,
		accuracy,negativePrefetch,_avsp,preserve_center,chroma_placement,func,env,float16_out);
}


PClip FilteredResizeMT::CreateResizeV(PClip clip, double subrange_top, double subrange_height, int target_height,
                    uint8_t _threads,bool _sleep,int range_mode,bool desample,int accuracy,int ChromaS,uint8_t ShiftC,
					bool negativePrefetch,bool _avsp,bool preserve_center,ChromaLocation_e chroma_placement,
					bool ResizeH,ResamplingFunction* func,IScriptEnvironment* env,int float16_out)
{
	return new FilteredResizeV(clip, subrange_top, subrange_height, target_height,_threads,_sleep,range_mode,desample,
		accuracy,ChromaS,ShiftC,negativePrefetch,_avsp,preserve_center,chroma_placement,ResizeH,func,env,float16_out);
}


PClip FilteredResizeMT::CreateResize(PClip clip, int target_width, int target_height, int force,int _threads,
	bool _LogicalCores,bool _MaxPhysCores, bool _SetAffinity,bool _sleep,int prefetch,
	int range_mode,bool desample,int accuracy,int order,int thread_level,
	const AVSValue* args,ResamplingFunction* f,
	bool preserve_center,const char *placement_name,ChromaLocation_e forced_chroma_placement,
	IScriptEnvironment* env)
{
  // 0 - return unchanged if no resize needed
  // 1 - force H
  // 2 - force V
  // 3 - force H and V
  const bool force_H = (force==1) || (force==3);
  const bool force_V = (force==2) || (force==3);

  const VideoInfo& vi = clip->GetVideoInfo();
  double subrange_left = args[0].AsFloat(0), subrange_top = args[1].AsFloat(0);
  const bool negativePrefetch=(prefetch<0)?true:false;
  
  if (target_height <= 0)
    env->ThrowError("ResizeMT: Height must be greater than 0.");

  if (target_width <= 0) {
    env->ThrowError("ResizeMT: Width must be greater than 0.");
  }

  if ((range_mode<0) || (range_mode>4)) env->ThrowError("ResizeMT: [range] must be between 0 and 4.");
  
  if (vi.IsFloat16() && !((env->GetCPUFlags() & CPUF_SSSE3) == CPUF_SSSE3))
	   env->ThrowError("ResizeMT: FLOAT16 requires SSSE3.");

  prefetch=abs(prefetch);
  if (prefetch>MAX_THREAD_POOL) env->ThrowError("ResizeMT: [prefetch] can't be higher than %d.",MAX_THREAD_POOL);
  if (prefetch==0) prefetch=1;
  if ((_threads<0) || (_threads>MAX_MT_THREADS)) env->ThrowError("ResizeMT: [threads] must be between 0 and %d.",MAX_MT_THREADS);
  if ((accuracy<0) || (accuracy>2)) env->ThrowError("ResizeMT: [accuracy] must be between 0 and 2.");
  if ((order<0) || (order>2)) env->ThrowError("ResizeMT: [order] must be between 0 and 2.");
	if ((thread_level<1) || (thread_level>7))
		env->ThrowError("ResizeMT: [ThreadLevel] must be between 1 and 7.");

  const bool avsp=env->FunctionExists("ConvertBits");  
  const bool isRGBPfamily = vi.IsPlanarRGB() || vi.IsPlanarRGBA();
  const bool grey = vi.IsY();  
  const bool isAlphaChannel = vi.IsYUVA() || vi.IsPlanarRGBA();
  const uint8_t bits_per_pixel = (uint8_t)vi.BitsPerComponent();


	bool has_at_least_v11=true;
	try { env->CheckVersion(11); } catch (const AvisynthError&) { has_at_least_v11=false; }

  // use forced_chroma_placement >= 0 and placement_name == nullptr together
  ChromaLocation_e chroma_placement = forced_chroma_placement >= 0 ? forced_chroma_placement : AVS_CHROMA_UNUSED;
  if (placement_name)
  {
    // no format-oriented defaults
    if (vi.Is411() || vi.Is420() || vi.Is422())
	{
      // placement explicite parameter like in ConvertToXXX or Text
      // input frame properties, if "auto"
      // When called from ConvertToXXX, chroma is not involved.
      auto frame0 = clip->GetFrame(0, env);
      const AVSMap* props = has_at_least_v11 ? env->getFramePropsRO(frame0):nullptr;
      chromaloc_parse_merge_with_props(vi, placement_name, props, /* ref*/chroma_placement, AVS_CHROMA_UNUSED /*default*/, env);
    }
  }


  if (vi.IsPlanar() && !grey && !isRGBPfamily)
  {
    int  mask;
	
	mask = (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1;
    if ((target_height & mask)!=0)
      env->ThrowError("ResizeMT: Planar destination height must be a multiple of %d.", mask+1);
  
    mask = (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1;
    if ((target_width & mask)!=0)
      env->ThrowError("ResizeMT: Planar destination width must be a multiple of %d.", mask+1);
  
  }

  double subrange_width=(desample)?args[2].AsDblDef(target_width):args[2].AsDblDef(vi.width);
  double subrange_height=(desample)?args[3].AsDblDef(target_height):args[3].AsDblDef(vi.height);

  // Crop style syntax
  if (desample)
  {
	if (subrange_width  <= 0.0) subrange_width  = target_width  - subrange_left + subrange_width;
	if (subrange_height <= 0.0) subrange_height = target_height - subrange_top  + subrange_height;
  }
  else
  {
	if (subrange_width  <= 0.0) subrange_width  = vi.width  - subrange_left + subrange_width;
	if (subrange_height <= 0.0) subrange_height = vi.height - subrange_top  + subrange_height;
  }

  // Packed RGB is bottom-top reversed
  if (vi.IsRGB() && !isRGBPfamily)
  {
	  if (desample)
		subrange_top = target_height - subrange_top - subrange_height;
	  else
		subrange_top = vi.height - subrange_top - subrange_height;
  }

  const int shift = (!grey && vi.IsPlanar() && !isRGBPfamily) ? vi.GetPlaneWidthSubsampling(PLANAR_U) : 0;
  int SizeH;

  if (desample) SizeH=f->GetDesamplingData(target_width, subrange_left, subrange_width, vi.width,bits_per_pixel, 0.5, 0.5,shift,env);
  else SizeH=target_width;

  if (SizeH==-1) env->ThrowError("ResizeMT: Error while GetDesamplingData");

  bool fast_resize=((env->GetCPUFlags() & CPUF_SSSE3) == CPUF_SSSE3) && vi.IsPlanar();

  PClip result;
  // ensure that the intermediate area is maximal
  const double area_FirstH = (desample)?subrange_height*vi.width:subrange_height*target_width;
  const double area_FirstV = (desample)?subrange_width*vi.height:subrange_width*target_height;

  bool VFirst;

  if (desample)
  {
	  switch(order)
	  {
		case 0 : VFirst=(vi.IsFloat16() || (bits_per_pixel==32))?(area_FirstH<area_FirstV):(area_FirstH>=area_FirstV); break;
		case 1 : VFirst=true; break;
		case 2 : VFirst=false; break;
		default : VFirst=(vi.IsFloat16() || (bits_per_pixel==32))?(area_FirstH<area_FirstV):(area_FirstH>=area_FirstV); break;
	  }
  }
  else VFirst=(vi.IsFloat16() || (bits_per_pixel==32))?(area_FirstH>=area_FirstV):(area_FirstH<area_FirstV);
  
  const bool FTurnL=(!avsp) && (env->FunctionExists("FTurnLeft") && ((env->GetCPUFlags() & CPUF_SSE2)!=0)) && (!vi.IsRGB());
  const bool FTurnR=(!avsp) && (env->FunctionExists("FTurnRight") && ((env->GetCPUFlags() & CPUF_SSE2)!=0)) && (!vi.IsRGB());

  auto turnRightFunction = (FTurnR) ? "FTurnRight" : "TurnRight";
  auto turnLeftFunction =  (FTurnL) ? "FTurnLeft" : "TurnLeft";

  uint8_t plane_range[4];

	if ((range_mode!=1) && (range_mode!=4))
	{
		if (vi.IsYUV())
		{
			plane_range[0]=2;
			plane_range[1]=3;
			plane_range[2]=3;
		}
		else
		{
			if (grey)
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=(range_mode==0) ? 2 : range_mode;
			}
			else
			{
				for (uint8_t i=0; i<3; i++)
					plane_range[i]=1;
			}
		}
	}
	else
	{
		if (vi.IsRGB()) range_mode=1;

		for (uint8_t i=0; i<3; i++)
			plane_range[i]=range_mode;
	}
	plane_range[3]=1;

	bool step1,step2;

  bool CropV,CropH;

  if (desample)
  {
	  CropV=((subrange_top==int(subrange_top)) && (subrange_height==vi.height)
		&& (subrange_top>=0) && ((subrange_top+subrange_height)<= target_height));
	  CropH=((subrange_left==int(subrange_left)) && (subrange_width==vi.width)
		  && (subrange_left>=0) && ((subrange_left+subrange_width)<=target_width));
  }
  else
  {
	  CropV=((subrange_top==int(subrange_top)) && (subrange_height==target_height)
		&& (subrange_top>=0) && ((subrange_top+subrange_height)<= vi.height));
	  CropH=((subrange_left==int(subrange_left)) && (subrange_width==target_width)
		  && (subrange_left>=0) && ((subrange_left+subrange_width)<=vi.width));
  }


  if (VFirst)
  {
	if ((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height)) step1=false;
	else
	{
		if (CropV)
		{
			const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;

			if (((int(subrange_top) | int(subrange_height)) & mask) == 0) step1=false;
			else step1=true;
		}
		else step1=true;
	}
	step1=force_V || step1;

	if (!((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width)))
	{
		if (CropH)
		{
			const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

		    if (((int(subrange_left) | int(subrange_width)) & mask) == 0) step2=false;
			else step2=true;
		}
		else step2=true;
	}
	else step2=false;
	step2=force_H || step2;
  }
  else
  {
	if ((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width)) step1=false;
	else
	{
		if (CropH)
		{
			const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

		    if (((int(subrange_left) | int(subrange_width)) & mask) == 0) step1=false;
			else step1=true;
		}
		else step1=true;
	}
	step1=force_H || step1;

	if (!((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height)))
	{
		if (CropV)
		{
			const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;
				
			if (((int(subrange_top) | int(subrange_height)) & mask) == 0) step2=false;
			else step2=true;
		}
		else step2=true;
	}
	else step2=false;
	step2=force_V || step2;
  }

	int float16_first=-1,float16_second=-1;

	if (vi.IsFloat16() && step1 && step2)
	{
		float16_first = 0;
		float16_second = 1;
	}

	uint8_t threads_number=1;

	if ((_threads!=1) && (step1 || step2))
	{
		const ThreadLevelName TabLevel[8]={NoneThreadLevel,IdleThreadLevel,LowestThreadLevel,
			BelowThreadLevel,NormalThreadLevel,AboveThreadLevel,HighestThreadLevel,CriticalThreadLevel};

		if (!poolInterface->CreatePool(prefetch)) env->ThrowError("ResizeMT: Unable to create ThreadPool!");

		threads_number=poolInterface->GetThreadNumber(_threads,_LogicalCores);

		if (threads_number==0) env->ThrowError("ResizeMT: Error with the TheadPool while getting CPU info!");

		if (threads_number>1)
		{
			if (prefetch>1)
			{
				if (_SetAffinity && (prefetch<=poolInterface->GetPhysicalCoreNumber()))
				{
					float delta=(float)poolInterface->GetPhysicalCoreNumber()/(float)prefetch,Offset=0.0f;

					for(uint8_t i=0; i<prefetch; i++)
					{
						if (!poolInterface->AllocateThreads(threads_number,(uint8_t)ceil(Offset),0,_MaxPhysCores,
							true,true,TabLevel[thread_level],i))
						{
							poolInterface->DeAllocateAllThreads(true);
							env->ThrowError("ResizeMT: Error with the TheadPool while allocating threadpool!");
						}
						Offset+=delta;
					}
				}
				else
				{
					if (!poolInterface->AllocateThreads(threads_number,0,0,_MaxPhysCores,false,true,TabLevel[thread_level],-1))
					{
						poolInterface->DeAllocateAllThreads(true);
						env->ThrowError("ResizeMT: Error with the TheadPool while allocating threadpool!");
					}
				}
			}
			else
			{
				if (!poolInterface->AllocateThreads(threads_number,0,0,_MaxPhysCores,_SetAffinity,true,TabLevel[thread_level],-1))
				{
					poolInterface->DeAllocateAllThreads(true);
					env->ThrowError("ResizeMT: Error with the TheadPool while allocating threadpool!");
				}
			}
		}
	}

  if (!fast_resize)
  {
	  if (VFirst)
	  {
		if ((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height) && !force_V) result=clip;
		else
		{
			if (CropV)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;

				if (((int(subrange_top) | int(subrange_height)) & mask) == 0)
				{
					if (desample) result=clip;
					else
					{
						AVSValue sargs[6] = {clip,0,int(subrange_top),vi.width,int(subrange_height),true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeV(clip, subrange_top, subrange_height, target_height,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
					preserve_center,chroma_placement,false,f,env,-1);
			}
			else result = CreateResizeV(clip, subrange_top, subrange_height, target_height,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
				preserve_center,chroma_placement,false,f,env,-1);
		}
		if (!((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width) && !force_H))
		{
			if (CropH)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

			    if (((int(subrange_left) | int(subrange_width)) & mask) == 0)
				{
					if (!desample)
					{
						AVSValue sargs[6] = {result,int(subrange_left),0,int(subrange_width),target_height,true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else
				{
					if (!vi.IsRGB() || isRGBPfamily)
					{
						if (vi.Is422() || vi.IsYUY2() || vi.IsYV411())
						{
							const int shift = vi.GetPlaneWidthSubsampling(PLANAR_U);
							const int div   = 1 << shift;

							AVSValue v,vv,vu,va;
							
							if (avsp)
							{
								AVSValue sargs[2] = {result,"Y"};
								
								v=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								sargs[1]="U";
								vu=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								sargs[1]="V";
								vv=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								if (isAlphaChannel)
								{
									sargs[1]="A";
									va=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								}
							}
							else
							{
								vu = env->Invoke("UtoY8",result).AsClip();
								vv = env->Invoke("VtoY8",result).AsClip();
								v = env->Invoke("ConvertToY8",result).AsClip();								
							}
							
							v = env->Invoke(turnRightFunction,v).AsClip();
							vu = env->Invoke(turnRightFunction,vu).AsClip();
							vv = env->Invoke(turnRightFunction,vv).AsClip();
							if (isAlphaChannel) va = env->Invoke(turnRightFunction,va).AsClip();
							v = CreateResizeV(v.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,plane_range[0],desample,accuracy,0,shift,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);

							VideoInfo vR = v.AsClip()->GetVideoInfo();
							int ChromaS=vR.height >> shift;

							vu = CreateResizeV(vu.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,plane_range[1],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							vv = CreateResizeV(vv.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,plane_range[2],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							if (isAlphaChannel) va = CreateResizeV(va.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,plane_range[3],desample,accuracy,0,shift,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							v = env->Invoke(turnLeftFunction,v).AsClip();
							vu = env->Invoke(turnLeftFunction,vu).AsClip();
							vv = env->Invoke(turnLeftFunction,vv).AsClip();
							if (isAlphaChannel) va = env->Invoke(turnLeftFunction,va).AsClip();

						    AVSValue ytouvargs[4] = {vu,vv,v,va};
						    if (isAlphaChannel) result=env->Invoke("YtoUV",AVSValue(ytouvargs,4)).AsClip();
							else result=env->Invoke("YtoUV",AVSValue(ytouvargs,3)).AsClip();
						    if (vi.IsYUY2()) result=env->Invoke("ConvertToYUY2",result).AsClip();
						}
						else
						{
							result=env->Invoke(turnRightFunction,result).AsClip();
							result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							result=env->Invoke(turnLeftFunction,result).AsClip();
						}
					}
					else
					{
						result=env->Invoke(turnLeftFunction,result).AsClip();
						result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						result=env->Invoke(turnRightFunction,result).AsClip();
					}
				}
			}
			else
			{
				if (!vi.IsRGB() || isRGBPfamily)
				{
				    if (vi.Is422() || vi.IsYUY2() || vi.IsYV411())
					{
						const int shift = vi.GetPlaneWidthSubsampling(PLANAR_U);
						const int div   = 1 << shift;

						AVSValue v,vv,vu,va;
						
						if (avsp)
						{
							AVSValue sargs[2] = {result,"Y"};
								
							v=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							sargs[1]="U";
							vu=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							sargs[1]="V";
							vv=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							if (isAlphaChannel)
							{
								sargs[1]="A";
								va=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							}
						}
						else
						{
							vu = env->Invoke("UtoY8",result).AsClip();
							vv = env->Invoke("VtoY8",result).AsClip();
							v = env->Invoke("ConvertToY8",result).AsClip();								
						}
			
						v = env->Invoke(turnRightFunction,v).AsClip();
						vu = env->Invoke(turnRightFunction,vu).AsClip();
						vv = env->Invoke(turnRightFunction,vv).AsClip();
						if (isAlphaChannel) va = env->Invoke(turnRightFunction,va).AsClip();
						v = CreateResizeV(v.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,plane_range[0],desample,accuracy,0,shift,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);

						VideoInfo vR = v.AsClip()->GetVideoInfo();
						int ChromaS=vR.height >> shift;

						vu = CreateResizeV(vu.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,plane_range[1],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						vv = CreateResizeV(vv.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,plane_range[2],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						if (isAlphaChannel) va = CreateResizeV(va.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,plane_range[3],desample,accuracy,0,shift,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						v = env->Invoke(turnLeftFunction,v).AsClip();
						vu = env->Invoke(turnLeftFunction,vu).AsClip();
						vv = env->Invoke(turnLeftFunction,vv).AsClip();
						if (isAlphaChannel) va = env->Invoke(turnLeftFunction,va).AsClip();
							
					    AVSValue ytouvargs[4] = {vu,vv,v,va};
					    if (isAlphaChannel) result=env->Invoke("YtoUV",AVSValue(ytouvargs,4)).AsClip();
						else result=env->Invoke("YtoUV",AVSValue(ytouvargs,3)).AsClip();
					    if (vi.IsYUY2()) result=env->Invoke("ConvertToYUY2",result).AsClip();
					}
					else
					{
						result=env->Invoke(turnRightFunction,result).AsClip();
						result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						result=env->Invoke(turnLeftFunction,result).AsClip();
					}
				}
				else
				{
					result=env->Invoke(turnLeftFunction,result).AsClip();
					result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
						preserve_center,chroma_placement,true,f,env,-1);
					result=env->Invoke(turnRightFunction,result).AsClip();
				}
			}
		}
	  }
	  else
	  {
		if ((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width) && !force_H) result=clip;
		else
		{
			if (CropH)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

			    if (((int(subrange_left) | int(subrange_width)) & mask) == 0)
				{
					if (desample) result=clip;
					else
					{
						AVSValue sargs[6] = {clip,int(subrange_left),0,int(subrange_width),vi.height,true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else
				{
					if (!vi.IsRGB() || isRGBPfamily)
					{
					    if (vi.Is422() || vi.IsYUY2() || vi.IsYV411())
						{
							const int shift = vi.GetPlaneWidthSubsampling(PLANAR_U);
							const int div   = 1 << shift;

							AVSValue v,vv,vu,va;
							
							if (avsp)
							{
								AVSValue sargs[2] = {clip,"Y"};
								
								v=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								sargs[1]="U";
								vu=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								sargs[1]="V";
								vv=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								if (isAlphaChannel)
								{
									sargs[1]="A";
									va=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
								}
							}
							else
							{
								vu = env->Invoke("UtoY8",clip).AsClip();
								vv = env->Invoke("VtoY8",clip).AsClip();
								v = env->Invoke("ConvertToY8",clip).AsClip();								
							}		

							v = env->Invoke(turnRightFunction,v).AsClip();
							vu = env->Invoke(turnRightFunction,vu).AsClip();
							vv = env->Invoke(turnRightFunction,vv).AsClip();
							if (isAlphaChannel) va = env->Invoke(turnRightFunction,va).AsClip();
							v = CreateResizeV(v.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:plane_range[0],desample,accuracy,0,shift,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);

							VideoInfo vR = v.AsClip()->GetVideoInfo();
							int ChromaS=vR.height >> shift;

							vu = CreateResizeV(vu.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,(step2)?1:plane_range[1],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							vv = CreateResizeV(vv.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,(step2)?1:plane_range[2],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							if (isAlphaChannel) va = CreateResizeV(va.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:plane_range[3],desample,accuracy,0,shift,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							v = env->Invoke(turnLeftFunction,v).AsClip();
							vu = env->Invoke(turnLeftFunction,vu).AsClip();
							vv = env->Invoke(turnLeftFunction,vv).AsClip();
							if (isAlphaChannel) va = env->Invoke(turnLeftFunction,va).AsClip();

						    AVSValue ytouvargs[4] = {vu,vv,v,va};
						    if (isAlphaChannel) result=env->Invoke("YtoUV",AVSValue(ytouvargs,4)).AsClip();
							else result=env->Invoke("YtoUV",AVSValue(ytouvargs,3)).AsClip();
						    if (vi.IsYUY2()) result=env->Invoke("ConvertToYUY2",result).AsClip();
						}
						else
						{
							result=env->Invoke(turnRightFunction,clip).AsClip();
							result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
								preserve_center,chroma_placement,true,f,env,-1);
							result=env->Invoke(turnLeftFunction,result).AsClip();
						}
					}
					else
					{
						result=env->Invoke(turnLeftFunction,clip).AsClip();
						result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						result=env->Invoke(turnRightFunction,result).AsClip();
					}
				}
			}
			else
			{
				if (!vi.IsRGB() || isRGBPfamily)
				{
					if (vi.Is422() || vi.IsYUY2() || vi.IsYV411())
					{
						const int shift = vi.GetPlaneWidthSubsampling(PLANAR_U);
						const int div   = 1 << shift;

						AVSValue v,vv,vu,va;
						
						if (avsp)
						{
							AVSValue sargs[2] = {clip,"Y"};
								
							v=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							sargs[1]="U";
							vu=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							sargs[1]="V";
							vv=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							if (isAlphaChannel)
							{
								sargs[1]="A";
								va=env->Invoke("PlaneToY",AVSValue(sargs,2)).AsClip();
							}
						}
						else
						{
							vu = env->Invoke("UtoY8",clip).AsClip();
							vv = env->Invoke("VtoY8",clip).AsClip();
							v = env->Invoke("ConvertToY8",clip).AsClip();								
						}
						
						v = env->Invoke(turnRightFunction,v).AsClip();
						vu = env->Invoke(turnRightFunction,vu).AsClip();
						vv = env->Invoke(turnRightFunction,vv).AsClip();
						if (isAlphaChannel) va = env->Invoke(turnRightFunction,va).AsClip();
						v = CreateResizeV(v.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:plane_range[0],desample,accuracy,0,shift,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);

						VideoInfo vR = v.AsClip()->GetVideoInfo();
						int ChromaS=vR.height >> shift;

						vu = CreateResizeV(vu.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,(step2)?1:plane_range[1],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						vv = CreateResizeV(vv.AsClip(), subrange_left/div, subrange_width/div, target_width >> shift,threads_number,_sleep,(step2)?1:plane_range[2],desample,accuracy,ChromaS,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						if (isAlphaChannel) va = CreateResizeV(va.AsClip(), subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:plane_range[3],desample,accuracy,0,shift,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						v = env->Invoke(turnLeftFunction,v).AsClip();
						vu = env->Invoke(turnLeftFunction,vu).AsClip();
						vv = env->Invoke(turnLeftFunction,vv).AsClip();
						if (isAlphaChannel) va = env->Invoke(turnLeftFunction,va).AsClip();

					    AVSValue ytouvargs[4] = {vu,vv,v,va};
					    if (isAlphaChannel) result=env->Invoke("YtoUV",AVSValue(ytouvargs,4)).AsClip();
						else result=env->Invoke("YtoUV",AVSValue(ytouvargs,3)).AsClip();
					    if (vi.IsYUY2()) result=env->Invoke("ConvertToYUY2",result).AsClip();
					}
					else
					{
						result=env->Invoke(turnRightFunction,clip).AsClip();
						result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
							preserve_center,chroma_placement,true,f,env,-1);
						result=env->Invoke(turnLeftFunction,result).AsClip();
					}
				}
				else
				{
					result=env->Invoke(turnLeftFunction,clip).AsClip();
					result=CreateResizeV(result, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
						preserve_center,chroma_placement,true,f,env,-1);
					result=env->Invoke(turnRightFunction,result).AsClip();
				}
			}
		}
		if (!((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height) && !force_V))
		{
			if (CropV)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;
				
				if (((int(subrange_top) | int(subrange_height)) & mask) == 0)
				{
					if (!desample)
					{
						AVSValue sargs[6] = {result,0,int(subrange_top),target_width,int(subrange_height),true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeV(result, subrange_top, subrange_height, target_height,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
					preserve_center,chroma_placement,false,f,env,-1);
			}
			else result = CreateResizeV(result, subrange_top, subrange_height, target_height,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
				preserve_center,chroma_placement,false,f,env,-1);
		}
	  }
  }
  else
  {	  
	  if (VFirst)
	  {
		if ((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height) && !force_V) result=clip;
		else
		{
			if (CropV && !force_V)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;

				if (((int(subrange_top) | int(subrange_height)) & mask) == 0)
				{
					if (desample) result=clip;
					else
					{
						AVSValue sargs[6] = {clip,0,int(subrange_top),vi.width,int(subrange_height),true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeV(clip, subrange_top, subrange_height, target_height,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
					preserve_center,chroma_placement,false,f,env,float16_first);
			}
			else result = CreateResizeV(clip, subrange_top, subrange_height, target_height,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
				preserve_center,chroma_placement,false,f,env,float16_first);
		}
		if (!((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width) && !force_H))
		{
			if (CropH  && !force_H)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

			    if (((int(subrange_left) | int(subrange_width)) & mask) == 0)
				{
					if (!desample)
					{
						AVSValue sargs[6] = {result,int(subrange_left),0,int(subrange_width),target_height,true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeH(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,negativePrefetch,avsp,
					preserve_center,chroma_placement,f,env,float16_second);
			}
			else result = CreateResizeH(result, subrange_left, subrange_width, target_width,threads_number,_sleep,range_mode,desample,accuracy,negativePrefetch,avsp,
				preserve_center,chroma_placement,f,env,float16_second);
		}		
	  }
	  else
	  {
		if ((subrange_left==0) && (subrange_width==target_width) && (subrange_width==vi.width) && !force_H) result=clip;
		else
		{
			if (CropH  && !force_H)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneWidthSubsampling(PLANAR_U)) - 1 : 0;

			    if (((int(subrange_left) | int(subrange_width)) & mask) == 0)
				{
					if (desample) result=clip;
					else
					{
						AVSValue sargs[6] = {clip,int(subrange_left),0,int(subrange_width),vi.height,true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeH(clip, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,negativePrefetch,avsp,
					preserve_center,chroma_placement,f,env,float16_first);
			}
			else result = CreateResizeH(clip, subrange_left, subrange_width, target_width,threads_number,_sleep,(step2)?1:range_mode,desample,accuracy,negativePrefetch,avsp,
				preserve_center,chroma_placement,f,env,float16_first);
		}
		if (!((subrange_top==0) && (subrange_height==target_height) && (subrange_height==vi.height) && !force_V))
		{
			if (CropV  && !force_V)
			{
				const int mask = (vi.IsPlanar() && !grey && !isRGBPfamily) ? (1 << vi.GetPlaneHeightSubsampling(PLANAR_U)) - 1 : 0;
				
				if (((int(subrange_top) | int(subrange_height)) & mask) == 0)
				{
					if (!desample)
					{
						AVSValue sargs[6] = {result,0,int(subrange_top),target_width,int(subrange_height),true};
						result=env->Invoke("Crop",AVSValue(sargs,6)).AsClip();
					}
				}
				else result = CreateResizeV(result, subrange_top, subrange_height, target_height,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
					preserve_center,chroma_placement,false,f,env,float16_second);
			}
			else result = CreateResizeV(result, subrange_top, subrange_height, target_height,threads_number,_sleep,range_mode,desample,accuracy,0,0,negativePrefetch,avsp,
				preserve_center,chroma_placement,false,f,env,float16_second);
		}
	  }
  }
  
  return result;
}


AVSValue __cdecl FilteredResizeMT::Create_PointResize(AVSValue args, void*, IScriptEnvironment* env)
{
  PointFilter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_BilinearResize(AVSValue args, void*, IScriptEnvironment* env)
{
  TriangleFilter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_BicubicResize(AVSValue args, void*, IScriptEnvironment* env)
{
  MitchellNetravaliFilter f(args[3].AsDblDef(1./3.), args[4].AsDblDef(1./3.));
  const int force = args[9].AsInt(0);

  bool preserve_center = args[10].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[11].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 12;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[5],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_LanczosResize(AVSValue args, void*, IScriptEnvironment* env)
{
  LanczosFilter f(args[7].AsInt(3));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_Lanczos4Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  LanczosFilter f(4);
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_BlackmanResize(AVSValue args, void*, IScriptEnvironment* env)
{
  BlackmanFilter f(args[7].AsInt(4));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_Spline16Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline16Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_Spline36Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline36Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_Spline64Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline64Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_GaussianResize(AVSValue args, void*, IScriptEnvironment* env)
{
  GaussianFilter f(args[7].AsFloat(30.0f),args[8].AsFloat(2.0f),args[9].AsFloat(4.0f));
  const int force = args[10].AsInt(0);

  bool preserve_center = args[11].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[12].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 13;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_SincResize(AVSValue args, void*, IScriptEnvironment* env)
{
  SincFilter f(args[7].AsInt(4));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_SinPowerResize(AVSValue args, void*, IScriptEnvironment* env)
{
  SinPowerFilter f(args[7].AsFloat(2.5f));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_SincLin2Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  SincLin2Filter f(args[7].AsInt(15));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_UserDefined2Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  UserDefined2Filter f(args[3].AsFloat(121.0f),args[4].AsFloat(19.0f), args[5].AsFloat(2.3f));
  const int force = args[10].AsInt(0);

  bool preserve_center = args[11].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[12].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 13;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),false,0,0,args[Offset_Arg+7].AsInt(6),&args[6],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

// Desample functions

AVSValue __cdecl FilteredResizeMT::Create_DeBilinearResize(AVSValue args, void*, IScriptEnvironment* env)
{
  TriangleFilter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeBicubicResize(AVSValue args, void*, IScriptEnvironment* env)
{
  MitchellNetravaliFilter f(args[3].AsDblDef(1./3.), args[4].AsDblDef(1./3.));
  const int force = args[9].AsInt(0);

  bool preserve_center = args[10].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[11].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 12;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[5],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeLanczosResize(AVSValue args, void*, IScriptEnvironment* env)
{
  LanczosFilter f(args[7].AsInt(3));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeLanczos4Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  LanczosFilter f(4);
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeBlackmanResize(AVSValue args, void*, IScriptEnvironment* env)
{
  BlackmanFilter f(args[7].AsInt(4));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSpline16Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline16Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSpline36Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline36Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSpline64Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  Spline64Filter f;
  const int force = args[7].AsInt(0);

  bool preserve_center = args[8].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[9].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 10;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeGaussianResize(AVSValue args, void*, IScriptEnvironment* env)
{
  GaussianFilter f(args[7].AsFloat(30.0f),args[8].AsFloat(2.0f),args[9].AsFloat(4.0f));
  const int force = args[10].AsInt(0);

  bool preserve_center = args[11].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[12].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 13;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSincResize(AVSValue args, void*, IScriptEnvironment* env)
{
  SincFilter f(args[7].AsInt(4));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSinPowerResize(AVSValue args, void*, IScriptEnvironment* env)
{
  SinPowerFilter f(args[7].AsFloat(2.5f));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeSincLin2Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  SincLin2Filter f(args[7].AsInt(15));
  const int force = args[8].AsInt(0);

  bool preserve_center = args[9].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[10].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 11;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[3],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}

AVSValue __cdecl FilteredResizeMT::Create_DeUserDefined2Resize(AVSValue args, void*, IScriptEnvironment* env)
{
  UserDefined2Filter f(args[3].AsFloat(121.0f),args[4].AsFloat(19.0f),args[5].AsFloat(2.3f));
  const int force = args[10].AsInt(0);

  bool preserve_center = args[11].AsBool(true); // [keep_center] default Avisynth
  const char* placement_name = args[12].AsString("auto"); // [placement]s
  const ChromaLocation_e forced_chroma_placement = AVS_CHROMA_UNUSED; // no force, used internally

  const unsigned short Offset_Arg = 13;

  return CreateResize(args[0].AsClip(),args[1].AsInt(),args[2].AsInt(),force,args[Offset_Arg].AsInt(0),
	  args[Offset_Arg+1].AsBool(true),args[Offset_Arg+2].AsBool(true),args[Offset_Arg+3].AsBool(false),args[Offset_Arg+4].AsBool(false),
	  args[Offset_Arg+5].AsInt(0),args[Offset_Arg+6].AsInt(1),true,args[Offset_Arg+7].AsInt(0),args[Offset_Arg+8].AsInt(0),args[Offset_Arg+9].AsInt(6),&args[6],&f,
	  preserve_center,placement_name,forced_chroma_placement,env);
}
