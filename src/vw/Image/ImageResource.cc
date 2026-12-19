// __BEGIN_LICENSE__
//  Copyright (c) 2006-2013, United States Government as represented by the
//  Administrator of the National Aeronautics and Space Administration. All
//  rights reserved.
//
//  The NASA Vision Workbench is licensed under the Apache License,
//  Version 2.0 (the "License"); you may not use this file except in
//  compliance with the License. You may obtain a copy of the License at
//  http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
// __END_LICENSE__


/// \file ImageResource.cc
///
/// Defines a run-type-typed image buffer.
///
#include <vw/Core/Exception.h>
#include <vw/Core/FundamentalTypes.h>
#include <vw/Math/BBox.h>
#include <vw/Image/ImageResource.h>

#include <limits>
#include <cmath>

#include <boost/integer_traits.hpp>
#include <boost/smart_ptr/scoped_array.hpp>
#include <boost/smart_ptr/shared_array.hpp>

using namespace vw;

// -----------------------------------------------------------------
// Section for handling type conversion


/// Apply a cast from the src to the dest types
template <class SrcT, class DestT>
void channel_convert_cast(SrcT* src, DestT* dest) {
  *dest = DestT(*src);
}

// Simple integer type conversion functions
void channel_convert_uint16_to_uint8(uint16* src, uint8* dest) {
  *dest = uint8(*src / (65535/255));
}
void channel_convert_uint8_to_uint16(uint8* src, uint16* dest) {
  *dest = uint16(*src) * (65535/255);
}

/// Convert any integer into a float in the -1 to +1 range.
/// First convert from int to double, do the multiplication, then cast to float.
template <class SrcT, class DestT>
void channel_convert_int_to_float(SrcT* src, DestT* dest) {
  *dest = DestT(double(*src) * (double(1.0)/double(boost::integer_traits<SrcT>::const_max)));
}

/// Convert a float in the range -1 to +1 to an integer type.
template <class SrcT, class DestT>
void channel_convert_float_to_int(SrcT* src, DestT* dest) {
  if (*src > SrcT(1.0))
    *dest = boost::integer_traits<DestT>::const_max;
  else if (*src < SrcT(0.0))
    *dest = DestT(0);
  else
    *dest = DestT(double(*src) * double(boost::integer_traits<DestT>::const_max));
}

//------------------------------------------------------------------------------------
// Section for assigning max value

// Implementation for any integer
template <class DestT>
void channel_set_max_int(DestT* dest) {
  *dest = boost::integer_traits<DestT>::const_max;
}
// Implementation for any float type
template <class DestT>
void channel_set_max_float(DestT* dest) {
  *dest = DestT(1.0);
}

//------------------------------------------------------------------------------------
// Section for averaging channels

template <class T>
void channel_average(T* src, T* dest, int32 len) {
  typename AccumulatorType<T>::type accum = typename AccumulatorType<T>::type();
  for(int32 i=0; i<len; ++i) accum += src[i];
  *dest = accum / len;
}

//------------------------------------------------------------------------------------
// Premultiply section

template <class T>
void channel_premultiply_int(T* src, T* dst, int32 len) {
  double scale = src[len-1] / (double)(boost::integer_traits<T>::const_max);
  for(int32 i=0; i<len-1; ++i) dst[i] = T(round(src[i] * scale));
  dst[len-1] = src[len-1];
}

template <class T>
void channel_premultiply_float(T* src, T* dst, int32 len) {
  double scale = (double)(src[len-1]);
  for(int32 i=0; i<len-1; ++i) dst[i] = T(src[i] * scale);
  dst[len-1] = src[len-1];
}

//-----------------------------------------------------------------
// Unpremultiply section

template <class T>
void channel_unpremultiply_int(T* src, T* dst, int32 len) {
  double scale = src[len-1] / (double)(boost::integer_traits<T>::const_max);
  for(int32 i=0; i<len-1; ++i) dst[i] = T(round(src[i] / scale));
  dst[len-1] = src[len-1];
}

template <class T>
void channel_unpremultiply_float(T* src, T* dst, int32 len) {
  double scale = (double)(src[len-1]);
  for(int32 i=0; i<len-1; ++i) dst[i] = T(src[i] / scale);
  dst[len-1] = src[len-1];
}

namespace {

bool is_supported_channel_type(ChannelTypeEnum type) {
  switch (type) {
    case VW_CHANNEL_INT8:
    case VW_CHANNEL_UINT8:
    case VW_CHANNEL_INT16:
    case VW_CHANNEL_UINT16:
    case VW_CHANNEL_INT32:
    case VW_CHANNEL_UINT32:
    case VW_CHANNEL_INT64:
    case VW_CHANNEL_UINT64:
    case VW_CHANNEL_FLOAT32:
    case VW_CHANNEL_FLOAT64:
      return true;
    default:
      return false;
  }
}

template <class SrcT, class DstT,
          bool SrcIsFloat = !std::numeric_limits<SrcT>::is_integer,
          bool DstIsFloat = !std::numeric_limits<DstT>::is_integer>
struct ChannelConverter {
  static void apply(SrcT* src, DstT* dst, bool /*rescale*/) {
    channel_convert_cast(src, dst);
  }
};

template <class SrcT, class DstT>
struct ChannelConverter<SrcT, DstT, false, true> {
  static void apply(SrcT* src, DstT* dst, bool rescale) {
    if (rescale)
      channel_convert_int_to_float(src, dst);
    else
      channel_convert_cast(src, dst);
  }
};

template <class SrcT, class DstT>
struct ChannelConverter<SrcT, DstT, true, false> {
  static void apply(SrcT* src, DstT* dst, bool rescale) {
    if (rescale)
      channel_convert_float_to_int(src, dst);
    else
      channel_convert_cast(src, dst);
  }
};

template <>
struct ChannelConverter<uint8, uint16, false, false> {
  static void apply(uint8* src, uint16* dst, bool rescale) {
    if (rescale)
      channel_convert_uint8_to_uint16(src, dst);
    else
      channel_convert_cast(src, dst);
  }
};

template <>
struct ChannelConverter<uint16, uint8, false, false> {
  static void apply(uint16* src, uint8* dst, bool rescale) {
    if (rescale)
      channel_convert_uint16_to_uint8(src, dst);
    else
      channel_convert_cast(src, dst);
  }
};

template <class SrcT>
void dispatch_channel_convert_dst(ChannelTypeEnum dst_type, bool rescale,
                                  SrcT* src, void* dst) {
  switch (dst_type) {
    case VW_CHANNEL_INT8:    ChannelConverter<SrcT, int8>::apply(src, static_cast<int8*>(dst), rescale); break;
    case VW_CHANNEL_UINT8:   ChannelConverter<SrcT, uint8>::apply(src, static_cast<uint8*>(dst), rescale); break;
    case VW_CHANNEL_INT16:   ChannelConverter<SrcT, int16>::apply(src, static_cast<int16*>(dst), rescale); break;
    case VW_CHANNEL_UINT16:  ChannelConverter<SrcT, uint16>::apply(src, static_cast<uint16*>(dst), rescale); break;
    case VW_CHANNEL_INT32:   ChannelConverter<SrcT, int32>::apply(src, static_cast<int32*>(dst), rescale); break;
    case VW_CHANNEL_UINT32:  ChannelConverter<SrcT, uint32>::apply(src, static_cast<uint32*>(dst), rescale); break;
    case VW_CHANNEL_INT64:   ChannelConverter<SrcT, int64>::apply(src, static_cast<int64*>(dst), rescale); break;
    case VW_CHANNEL_UINT64:  ChannelConverter<SrcT, uint64>::apply(src, static_cast<uint64*>(dst), rescale); break;
    case VW_CHANNEL_FLOAT32: ChannelConverter<SrcT, float>::apply(src, static_cast<float*>(dst), rescale); break;
    case VW_CHANNEL_FLOAT64: ChannelConverter<SrcT, double>::apply(src, static_cast<double*>(dst), rescale); break;
    default: break;
  }
}

void dispatch_channel_convert(ChannelTypeEnum src_type, ChannelTypeEnum dst_type,
                              bool rescale, void* src, void* dst) {
  switch (src_type) {
    case VW_CHANNEL_INT8:    dispatch_channel_convert_dst(dst_type, rescale, static_cast<int8*>(src), dst); break;
    case VW_CHANNEL_UINT8:   dispatch_channel_convert_dst(dst_type, rescale, static_cast<uint8*>(src), dst); break;
    case VW_CHANNEL_INT16:   dispatch_channel_convert_dst(dst_type, rescale, static_cast<int16*>(src), dst); break;
    case VW_CHANNEL_UINT16:  dispatch_channel_convert_dst(dst_type, rescale, static_cast<uint16*>(src), dst); break;
    case VW_CHANNEL_INT32:   dispatch_channel_convert_dst(dst_type, rescale, static_cast<int32*>(src), dst); break;
    case VW_CHANNEL_UINT32:  dispatch_channel_convert_dst(dst_type, rescale, static_cast<uint32*>(src), dst); break;
    case VW_CHANNEL_INT64:   dispatch_channel_convert_dst(dst_type, rescale, static_cast<int64*>(src), dst); break;
    case VW_CHANNEL_UINT64:  dispatch_channel_convert_dst(dst_type, rescale, static_cast<uint64*>(src), dst); break;
    case VW_CHANNEL_FLOAT32: dispatch_channel_convert_dst(dst_type, rescale, static_cast<float*>(src), dst); break;
    case VW_CHANNEL_FLOAT64: dispatch_channel_convert_dst(dst_type, rescale, static_cast<double*>(src), dst); break;
    default: break;
  }
}

void dispatch_channel_set_max(ChannelTypeEnum dst_type, void* dst) {
  switch (dst_type) {
    case VW_CHANNEL_INT8:    channel_set_max_int(static_cast<int8*>(dst)); break;
    case VW_CHANNEL_UINT8:   channel_set_max_int(static_cast<uint8*>(dst)); break;
    case VW_CHANNEL_INT16:   channel_set_max_int(static_cast<int16*>(dst)); break;
    case VW_CHANNEL_UINT16:  channel_set_max_int(static_cast<uint16*>(dst)); break;
    case VW_CHANNEL_INT32:   channel_set_max_int(static_cast<int32*>(dst)); break;
    case VW_CHANNEL_UINT32:  channel_set_max_int(static_cast<uint32*>(dst)); break;
    case VW_CHANNEL_INT64:   channel_set_max_int(static_cast<int64*>(dst)); break;
    case VW_CHANNEL_UINT64:  channel_set_max_int(static_cast<uint64*>(dst)); break;
    case VW_CHANNEL_FLOAT32: channel_set_max_float(static_cast<float*>(dst)); break;
    case VW_CHANNEL_FLOAT64: channel_set_max_float(static_cast<double*>(dst)); break;
    default: break;
  }
}

void dispatch_channel_average(ChannelTypeEnum type, void* src, void* dst,
                              int32 len) {
  switch (type) {
    case VW_CHANNEL_INT8:    channel_average(static_cast<int8*>(src), static_cast<int8*>(dst), len); break;
    case VW_CHANNEL_UINT8:   channel_average(static_cast<uint8*>(src), static_cast<uint8*>(dst), len); break;
    case VW_CHANNEL_INT16:   channel_average(static_cast<int16*>(src), static_cast<int16*>(dst), len); break;
    case VW_CHANNEL_UINT16:  channel_average(static_cast<uint16*>(src), static_cast<uint16*>(dst), len); break;
    case VW_CHANNEL_INT32:   channel_average(static_cast<int32*>(src), static_cast<int32*>(dst), len); break;
    case VW_CHANNEL_UINT32:  channel_average(static_cast<uint32*>(src), static_cast<uint32*>(dst), len); break;
    case VW_CHANNEL_INT64:   channel_average(static_cast<int64*>(src), static_cast<int64*>(dst), len); break;
    case VW_CHANNEL_UINT64:  channel_average(static_cast<uint64*>(src), static_cast<uint64*>(dst), len); break;
    case VW_CHANNEL_FLOAT32: channel_average(static_cast<float*>(src), static_cast<float*>(dst), len); break;
    case VW_CHANNEL_FLOAT64: channel_average(static_cast<double*>(src), static_cast<double*>(dst), len); break;
    default: break;
  }
}

void dispatch_channel_premultiply(ChannelTypeEnum type, void* src, void* dst,
                                  int32 len) {
  switch (type) {
    case VW_CHANNEL_INT8:    channel_premultiply_int(static_cast<int8*>(src), static_cast<int8*>(dst), len); break;
    case VW_CHANNEL_UINT8:   channel_premultiply_int(static_cast<uint8*>(src), static_cast<uint8*>(dst), len); break;
    case VW_CHANNEL_INT16:   channel_premultiply_int(static_cast<int16*>(src), static_cast<int16*>(dst), len); break;
    case VW_CHANNEL_UINT16:  channel_premultiply_int(static_cast<uint16*>(src), static_cast<uint16*>(dst), len); break;
    case VW_CHANNEL_INT32:   channel_premultiply_int(static_cast<int32*>(src), static_cast<int32*>(dst), len); break;
    case VW_CHANNEL_UINT32:  channel_premultiply_int(static_cast<uint32*>(src), static_cast<uint32*>(dst), len); break;
    case VW_CHANNEL_INT64:   channel_premultiply_int(static_cast<int64*>(src), static_cast<int64*>(dst), len); break;
    case VW_CHANNEL_UINT64:  channel_premultiply_int(static_cast<uint64*>(src), static_cast<uint64*>(dst), len); break;
    case VW_CHANNEL_FLOAT32: channel_premultiply_float(static_cast<float*>(src), static_cast<float*>(dst), len); break;
    case VW_CHANNEL_FLOAT64: channel_premultiply_float(static_cast<double*>(src), static_cast<double*>(dst), len); break;
    default: break;
  }
}

void dispatch_channel_unpremultiply(ChannelTypeEnum type, void* src, void* dst,
                                    int32 len) {
  switch (type) {
    case VW_CHANNEL_INT8:    channel_unpremultiply_int(static_cast<int8*>(src), static_cast<int8*>(dst), len); break;
    case VW_CHANNEL_UINT8:   channel_unpremultiply_int(static_cast<uint8*>(src), static_cast<uint8*>(dst), len); break;
    case VW_CHANNEL_INT16:   channel_unpremultiply_int(static_cast<int16*>(src), static_cast<int16*>(dst), len); break;
    case VW_CHANNEL_UINT16:  channel_unpremultiply_int(static_cast<uint16*>(src), static_cast<uint16*>(dst), len); break;
    case VW_CHANNEL_INT32:   channel_unpremultiply_int(static_cast<int32*>(src), static_cast<int32*>(dst), len); break;
    case VW_CHANNEL_UINT32:  channel_unpremultiply_int(static_cast<uint32*>(src), static_cast<uint32*>(dst), len); break;
    case VW_CHANNEL_INT64:   channel_unpremultiply_int(static_cast<int64*>(src), static_cast<int64*>(dst), len); break;
    case VW_CHANNEL_UINT64:  channel_unpremultiply_int(static_cast<uint64*>(src), static_cast<uint64*>(dst), len); break;
    case VW_CHANNEL_FLOAT32: channel_unpremultiply_float(static_cast<float*>(src), static_cast<float*>(dst), len); break;
    case VW_CHANNEL_FLOAT64: channel_unpremultiply_float(static_cast<double*>(src), static_cast<double*>(dst), len); break;
    default: break;
  }
}

} // namespace


//-----------------------------------------------------------------------------------------
// Main conversion functions




void vw::convert(ImageBuffer const& dst, ImageBuffer const& src, bool rescale) {
  VW_ASSERT(dst.format.cols==src.format.cols && dst.format.rows==src.format.rows,
            ArgumentErr() << "Destination buffer has wrong size.");

  // We only support a few special conversions, and the general case where
  // the source and destination formats are the same.  Below we assume that
  // we're doing a supported conversion, so we check first.
  if(dst.format.pixel_format != src.format.pixel_format) {
    // We freely convert between multi-channel and multi-plane images,
    // by aliasing the multi-channel buffer as a multi-plane buffer.
    if(src.format.pixel_format==VW_PIXEL_SCALAR && dst.format.planes==1
       && src.format.planes==num_channels(dst.format.pixel_format)) {
      ImageBuffer new_dst = dst;
      new_dst.format.pixel_format = VW_PIXEL_SCALAR;
      new_dst.format.planes = src.format.planes;
      new_dst.pstride = channel_size(dst.format.channel_type);
      return convert(new_dst, src);
    }
    else if(dst.format.pixel_format==VW_PIXEL_SCALAR && src.format.planes==1
            && dst.format.planes==num_channels(src.format.pixel_format)) {
      ImageBuffer new_src = src;
      new_src.format.pixel_format = VW_PIXEL_SCALAR;
      new_src.format.planes = dst.format.planes;
      new_src.pstride = channel_size(src.format.channel_type);
      return convert(dst, new_src);
    }
    // We support conversions between user specified generic pixel
    // types and the pixel types with an identical number of channels.
    if ((src.format.pixel_format == VW_PIXEL_SCALAR_MASKED     && dst.format.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.format.pixel_format == VW_PIXEL_SCALAR_MASKED     && src.format.pixel_format == VW_PIXEL_GRAYA) ||
        (src.format.pixel_format == VW_PIXEL_GRAY_MASKED       && dst.format.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.format.pixel_format == VW_PIXEL_GRAY_MASKED       && src.format.pixel_format == VW_PIXEL_GRAYA) ||
        (src.format.pixel_format == VW_PIXEL_RGB_MASKED        && dst.format.pixel_format == VW_PIXEL_RGBA) ||
        (dst.format.pixel_format == VW_PIXEL_RGB_MASKED        && src.format.pixel_format == VW_PIXEL_RGBA) ||
        (src.format.pixel_format == VW_PIXEL_GENERIC_1_CHANNEL && dst.format.pixel_format == VW_PIXEL_GRAY) ||
        (dst.format.pixel_format == VW_PIXEL_GENERIC_1_CHANNEL && src.format.pixel_format == VW_PIXEL_GRAY) ||
        (src.format.pixel_format == VW_PIXEL_GENERIC_2_CHANNEL && dst.format.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.format.pixel_format == VW_PIXEL_GENERIC_2_CHANNEL && src.format.pixel_format == VW_PIXEL_GRAYA) ||
        (src.format.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && dst.format.pixel_format == VW_PIXEL_RGB) ||
        (dst.format.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && src.format.pixel_format == VW_PIXEL_RGB) ||
        (src.format.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && dst.format.pixel_format == VW_PIXEL_XYZ) ||
        (dst.format.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && src.format.pixel_format == VW_PIXEL_XYZ) ||
        (src.format.pixel_format == VW_PIXEL_GENERIC_4_CHANNEL && dst.format.pixel_format == VW_PIXEL_RGBA) ||
        (dst.format.pixel_format == VW_PIXEL_GENERIC_4_CHANNEL && src.format.pixel_format == VW_PIXEL_RGBA)) {
      // Do nothing, these combinations are ok to convert.
    }
    // Other than that, we only support conversion between the core pixel formats
    else if((src.format.pixel_format!=VW_PIXEL_GRAY && src.format.pixel_format!=VW_PIXEL_GRAYA &&
              src.format.pixel_format!=VW_PIXEL_RGB  && src.format.pixel_format!=VW_PIXEL_RGBA  &&
              src.format.pixel_format!=VW_PIXEL_XYZ) ||
            (dst.format.pixel_format!=VW_PIXEL_GRAY && dst.format.pixel_format!=VW_PIXEL_GRAYA &&
              dst.format.pixel_format!=VW_PIXEL_RGB  && dst.format.pixel_format!=VW_PIXEL_RGBA  &&
              dst.format.pixel_format!=VW_PIXEL_XYZ)) {
      vw_throw(ArgumentErr() << "Source and destination buffers have incompatible pixel formats ("
               << pixel_format_name(src.format.pixel_format) << " vs. " << pixel_format_name(dst.format.pixel_format) << ").");
    }
  }

  // Gather some stats
  size_t src_channels = num_channels(src.format.pixel_format);
  size_t dst_channels = num_channels(dst.format.pixel_format);
  size_t src_chstride = channel_size(src.format.channel_type);
  size_t dst_chstride = channel_size(dst.format.channel_type);

  int32 copy_length = (src_channels==dst_channels) ? src_channels : (src_channels<3) ? 1 : (dst_channels>=3) ? 3 : 0;

  // Decide how alpha handling and other issues will be done
  bool unpremultiply_src = false, premultiply_src = false, premultiply_dst = false;
  {
    const ImageFormat& srcf = src.format, dstf = dst.format;
    bool src_alpha = (srcf.pixel_format == VW_PIXEL_GRAYA || dstf.pixel_format == VW_PIXEL_RGBA);
    bool dst_alpha = (dstf.pixel_format == VW_PIXEL_GRAYA || dstf.pixel_format == VW_PIXEL_RGBA);
    unpremultiply_src = (src_alpha && srcf.premultiplied && !dstf.premultiplied);
    premultiply_src   = (src_alpha && !dst_alpha && !srcf.premultiplied);
    premultiply_dst   = (src_alpha && dst_alpha && !srcf.premultiplied && dstf.premultiplied);
  }

  bool triplicate = src_channels<3    && dst_channels>=3;
  bool average    = src_channels >=3  && dst_channels<3;
  bool add_alpha  = src_channels%2==1 && dst_channels%2==0;
  bool copy_alpha = src_channels!=dst_channels && src_channels%2==0 && dst_channels%2==0;

  const ChannelTypeEnum src_type = src.format.channel_type;
  const ChannelTypeEnum dst_type = dst.format.channel_type;
  if(!is_supported_channel_type(src_type) || !is_supported_channel_type(dst_type))
    vw_throw(NoImplErr() << "Unsupported channel type combination in convert (" << src_type << ", " << dst_type << ")!");

  int32 max_channels = std::max(src_channels, dst_channels);

  boost::scoped_array<uint8> src_buf(new uint8[max_channels*src_chstride]);
  boost::scoped_array<uint8> dst_buf(new uint8[max_channels*dst_chstride]);

  // Loop through all of the pixels in the source data
  // - Data pointers are always in bytes, will be advanced according to data element size.
  uint8 *src_ptr_p = (uint8*)src.data;
  uint8 *dst_ptr_p = (uint8*)dst.data;
  for(uint32 p=0; p<src.format.planes; ++p) {
    uint8 *src_ptr_r = src_ptr_p;
    uint8 *dst_ptr_r = dst_ptr_p;
    for(uint32 r=0; r<src.format.rows; ++r) {
      uint8 *src_ptr_c = src_ptr_r;
      uint8 *dst_ptr_c = dst_ptr_r;
      for(uint32 c=0; c<src.format.cols; ++c) {

        // Setup the buffers, adjusting premultiplication if needed
        uint8 *src_ptr = src_ptr_c;
        uint8 *dst_ptr = dst_ptr_c;
        if(unpremultiply_src) {
          dispatch_channel_unpremultiply(src_type, src_ptr, src_buf.get(), src_channels);
          src_ptr = src_buf.get();
        }
        else if(premultiply_src) {
          dispatch_channel_premultiply(src_type, src_ptr, src_buf.get(), src_channels);
          src_ptr = src_buf.get();
        }

        // Copy/convert, unrolling the common multi-channel cases
        if(copy_length==4) {
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr,                dst_ptr);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+  src_chstride, dst_ptr+  dst_chstride);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+2*src_chstride, dst_ptr+2*dst_chstride);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+3*src_chstride, dst_ptr+3*dst_chstride);
        }
        else if(copy_length==3) {
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr,                dst_ptr);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+  src_chstride, dst_ptr+  dst_chstride);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+2*src_chstride, dst_ptr+2*dst_chstride);
        }
        else if(copy_length==2) {
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr,              dst_ptr);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+src_chstride, dst_ptr+dst_chstride);
        }
        else if(copy_length==1) {
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr, dst_ptr);
        }
        else {
          for(int32 ch=0; ch<copy_length; ++ch) {
            dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+ch*src_chstride, dst_ptr+ch*dst_chstride);
          }
        }

        // Handle the special pixel format conversions
        if(triplicate) {
          // Duplicate the input channel twice more
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr, dst_ptr+  dst_chstride);
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr, dst_ptr+2*dst_chstride);
        }
        else if(average) {
          for(int32 ch=0; ch<3; ++ch) {
            dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+ch*src_chstride, dst_buf.get()+ch*dst_chstride);
          }
          dispatch_channel_average(dst_type, dst_buf.get(), dst_ptr, 3);
        }
        if(copy_alpha) {
          dispatch_channel_convert(src_type, dst_type, rescale, src_ptr+(src_channels-1)*src_chstride, dst_ptr+(dst_channels-1)*dst_chstride);
        }
        else if(add_alpha) {
          dispatch_channel_set_max(dst_type, dst_ptr+(dst_channels-1)*dst_chstride);
        }

        // Finally, adjust destination premultiplication if needed
        if(premultiply_dst) {
          dispatch_channel_premultiply(dst_type, dst_ptr, dst_ptr, dst_channels);
        }
        // Advance pointers by the appropriate size in bytes
        src_ptr_c += src.cstride;
        dst_ptr_c += dst.cstride;
      }
      src_ptr_r += src.rstride;
      dst_ptr_r += dst.rstride;
    }
    src_ptr_p += src.pstride;
    dst_ptr_p += dst.pstride;
  }
} // End function convert


// TODO: Lots of duplicated code here, would be nice to clean up these functions.
void vw::can_convert(ImageFormat const& dst, ImageFormat const& src) {
  VW_ASSERT(dst.cols==src.cols && dst.rows==src.rows,
            ArgumentErr() << "Destination buffer has wrong size.");

  // We only support a few special conversions, and the general case where
  // the source and destination formats are the same.  Below we assume that
  // we're doing a supported conversion, so we check first.
  if(dst.pixel_format != src.pixel_format) {
    // We freely convert between multi-channel and multi-plane images,
    // by aliasing the multi-channel buffer as a multi-plane buffer.
    if(src.pixel_format==VW_PIXEL_SCALAR && dst.planes==1
       && src.planes==num_channels(dst.pixel_format)) {
      ImageFormat new_dst = dst;
      new_dst.pixel_format = VW_PIXEL_SCALAR;
      new_dst.planes = src.planes;
      return can_convert(new_dst, src);
    }
    else if(dst.pixel_format==VW_PIXEL_SCALAR && src.planes==1
            && dst.planes==num_channels(src.pixel_format)) {
      ImageFormat new_src = src;
      new_src.pixel_format = VW_PIXEL_SCALAR;
      new_src.planes = dst.planes;
      return can_convert(dst, new_src);
    }
    // We support conversions between user specified generic pixel
    // types and the pixel types with an identical number of channels.
    if ((src.pixel_format == VW_PIXEL_SCALAR_MASKED     && dst.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.pixel_format == VW_PIXEL_SCALAR_MASKED     && src.pixel_format == VW_PIXEL_GRAYA) ||
        (src.pixel_format == VW_PIXEL_GRAY_MASKED       && dst.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.pixel_format == VW_PIXEL_GRAY_MASKED       && src.pixel_format == VW_PIXEL_GRAYA) ||
        (src.pixel_format == VW_PIXEL_RGB_MASKED        && dst.pixel_format == VW_PIXEL_RGBA) ||
        (dst.pixel_format == VW_PIXEL_RGB_MASKED        && src.pixel_format == VW_PIXEL_RGBA) ||
        (src.pixel_format == VW_PIXEL_GENERIC_1_CHANNEL && dst.pixel_format == VW_PIXEL_GRAY) ||
        (dst.pixel_format == VW_PIXEL_GENERIC_1_CHANNEL && src.pixel_format == VW_PIXEL_GRAY) ||
        (src.pixel_format == VW_PIXEL_GENERIC_2_CHANNEL && dst.pixel_format == VW_PIXEL_GRAYA) ||
        (dst.pixel_format == VW_PIXEL_GENERIC_2_CHANNEL && src.pixel_format == VW_PIXEL_GRAYA) ||
        (src.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && dst.pixel_format == VW_PIXEL_RGB) ||
        (dst.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && src.pixel_format == VW_PIXEL_RGB) ||
        (src.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && dst.pixel_format == VW_PIXEL_XYZ) ||
        (dst.pixel_format == VW_PIXEL_GENERIC_3_CHANNEL && src.pixel_format == VW_PIXEL_XYZ) ||
        (src.pixel_format == VW_PIXEL_GENERIC_4_CHANNEL && dst.pixel_format == VW_PIXEL_RGBA) ||
        (dst.pixel_format == VW_PIXEL_GENERIC_4_CHANNEL && src.pixel_format == VW_PIXEL_RGBA)) {
      // Do nothing, these combinations are ok to convert.
    }
    // Other than that, we only support conversion between the core pixel formats
    else if((src.pixel_format!=VW_PIXEL_GRAY && src.pixel_format!=VW_PIXEL_GRAYA &&
              src.pixel_format!=VW_PIXEL_RGB  && src.pixel_format!=VW_PIXEL_RGBA  &&
              src.pixel_format!=VW_PIXEL_XYZ) ||
            (dst.pixel_format!=VW_PIXEL_GRAY && dst.pixel_format!=VW_PIXEL_GRAYA &&
              dst.pixel_format!=VW_PIXEL_RGB  && dst.pixel_format!=VW_PIXEL_RGBA  &&
              dst.pixel_format!=VW_PIXEL_XYZ)) {
      vw_throw(ArgumentErr() << "Source and destination buffers have incompatible pixel formats ("
               << pixel_format_name(src.pixel_format) << " vs. " << pixel_format_name(dst.pixel_format) << ").");
    }
  }

  if(!is_supported_channel_type(src.channel_type) || !is_supported_channel_type(dst.channel_type))
    vw_throw(NoImplErr() << "Unsupported channel type combination in convert (" 
                         << src.channel_type << ", " << dst.channel_type << ")!");

  // If we made it to the end, we can do this conversion.
}

//-----------------------------------------------------------------------------------
// SrcImageResource functions

ImageFormat SrcImageResource::format() const {
  ImageFormat fmt;
  fmt.cols         = this->cols();
  fmt.rows         = this->rows();
  fmt.planes       = this->planes();
  fmt.pixel_format = this->pixel_format();
  fmt.channel_type = this->channel_type();
  return fmt;
}

boost::shared_array<const uint8> SrcImageResource::native_ptr() const {
  boost::shared_array<const uint8> data(new uint8[native_size()]);
  this->read(ImageBuffer(format(), const_cast<uint8*>(data.get())), BBox2i(0,0,cols(),rows()));
  return data;
}

size_t SrcImageResource::native_size() const {
  // Cast to size_t first so the whole product is 64-bit. Otherwise it is
  // computed in 32-bit and overflows for images larger than 4 GB.
  return size_t(channel_size(channel_type())) * num_channels(pixel_format())
    * cols() * rows() * planes();
}
