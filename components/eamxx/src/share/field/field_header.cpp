#include "share/field/field_header.hpp"

#include <ekat_std_utils.hpp>

namespace scream {

FieldHeader::FieldHeader (const identifier_type& id)
 : m_identifier (id)
{
  m_tracking   = std::make_shared<FieldTracking>();
  m_alloc_prop = std::make_shared<FieldAllocProp>(get_type_size(id.data_type()));
  m_extra_data = std::make_shared<ExtraData>();

  // Let's add immediately this att, so that users don't need to check
  // if it already exist before adding string attributes for io.
  using stratts_t = std::map<std::string,std::string>;
  set_extra_data("io: string attributes",stratts_t());
}

void FieldHeader::
set_extra_data (const std::string& key,
                const std::any& data,
                const bool throw_if_existing)
{
  if (throw_if_existing) {
    EKAT_REQUIRE_MSG (m_extra_data->user.find(key)==m_extra_data->user.end(),
                        "Error! Key '" + key + "' already existing in "
                        "the extra data map of field '" + m_identifier.get_id_string() + "'.\n");
    m_extra_data->user[key] = data;
  } else {
    m_extra_data->user[key] = data;
  }
}

std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name) const {
  return alias(name,m_identifier.get_grid_name());
}
std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name, const std::string& grid_name) const {
  auto fid = get_identifier().clone(name).reset_grid(grid_name);
  auto fh = std::make_shared<FieldHeader>(fid);
  if (get_parent() != nullptr) {
    // If we're aliasing, we MUST keep track of the parent
    fh->create_parent_child_link(get_parent());
  }
  fh->m_tracking = m_tracking;
  fh->m_alloc_prop = m_alloc_prop;
  fh->m_extra_data = m_extra_data;
  return fh;
}

std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name, const std::map<FieldTag,std::string>& tag_names) const {
  return alias(name, m_identifier.get_grid_name(), tag_names);
}

std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name, const std::string& grid_name, const std::map<FieldTag,std::string>& tag_names) const {
  auto layout = get_identifier().get_layout().clone();
  layout.rename_dims(tag_names);
  auto fid = get_identifier().clone(name);
  fid.reset_grid(grid_name);
  fid.reset_layout(layout);
  auto fh = std::make_shared<FieldHeader>(fid);
  if (get_parent() != nullptr) {
    // If we're aliasing, we MUST keep track of the parent
    fh->create_parent_child_link(get_parent());
  }
  fh->m_tracking = m_tracking;
  fh->m_alloc_prop = m_alloc_prop;
  fh->m_extra_data = m_extra_data;
  return fh;
}

std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name, const std::map<std::string,std::string>& tag_names) const {
  return alias(name, m_identifier.get_grid_name(), tag_names);
}

std::shared_ptr<FieldHeader> FieldHeader::alias(const std::string& name, const std::string& grid_name, const std::map<std::string,std::string>& tag_names) const {
  auto layout = get_identifier().get_layout().clone();
  layout.rename_dims(tag_names);
  auto fid = get_identifier().clone(name);
  fid.reset_grid(grid_name);
  fid.reset_layout(layout);
  auto fh = std::make_shared<FieldHeader>(fid);
  if (get_parent() != nullptr) {
    // If we're aliasing, we MUST keep track of the parent
    fh->create_parent_child_link(get_parent());
  }
  fh->m_tracking = m_tracking;
  fh->m_alloc_prop = m_alloc_prop;
  fh->m_extra_data = m_extra_data;
  return fh;
}

bool FieldHeader::is_aliasing (const FieldHeader& rhs) const
{
  if (this==&rhs)
    return true;

  if (m_tracking==rhs.m_tracking and
      m_alloc_prop==rhs.m_alloc_prop and
      m_extra_data==rhs.m_extra_data)
    return true;

  auto p = get_parent();
  auto rhs_p = rhs.get_parent();
  if (p!=nullptr and rhs_p!=nullptr) {
    return p->is_aliasing(*rhs_p) and
           m_alloc_prop->get_subview_info()==rhs.m_alloc_prop->get_subview_info();
  }

  return false;
}

// ---------------- Free function -------------------- //

std::shared_ptr<FieldHeader>
create_subfield_header (const FieldIdentifier& id,
                        std::shared_ptr<FieldHeader> parent,
                        const int idim, const int k, const bool dynamic)
{
  // Sanity checks
  EKAT_REQUIRE_MSG (parent!=nullptr,
      "Error! Invalid pointer for parent header.\n");

  // Create header, and set up parent/child
  auto fh = std::make_shared<FieldHeader>(id);
  fh->create_parent_child_link(parent);

  // Create tracking, and set up parent/child
  fh->m_tracking = std::make_shared<FieldTracking>();
  fh->m_tracking->create_parent_child_link(parent->get_tracking_ptr());
  if (parent->get_tracking().get_time_stamp().is_valid()) {
    fh->m_tracking->update_time_stamp(parent->get_tracking().get_time_stamp());
  }

  // Create alloc props
  fh->m_alloc_prop = std::make_shared<FieldAllocProp>(parent->get_alloc_properties().subview(idim,k,dynamic));

  // A slice of constant data is constant (and already synced, since the parent was)
  if (parent->is_constant()) {
    fh->set_constant();
  }

  return fh;
}

// subfield with multiple, contiguous slices
std::shared_ptr<FieldHeader>
create_subfield_header(const FieldIdentifier& id,
                       std::shared_ptr<FieldHeader> parent, const int idim,
                       const int k_beg, const int k_end) {
  // Sanity checks
  EKAT_REQUIRE_MSG(parent != nullptr,
                   "Error! Invalid pointer for parent header.\n");
  EKAT_REQUIRE_MSG(k_end > k_beg,
                   "Error! Slice indices are invalid (non-increasing).\n");

  // Create header, and set up parent/child
  auto fh = std::make_shared<FieldHeader>(id);
  fh->create_parent_child_link(parent);

  // Create tracking, and set up parent/child
  fh->m_tracking = std::make_shared<FieldTracking>();
  fh->m_tracking->create_parent_child_link(parent->get_tracking_ptr());
  if (parent->get_tracking().get_time_stamp().is_valid()) {
    fh->m_tracking->update_time_stamp(parent->get_tracking().get_time_stamp());
  }

  // Create alloc props
  fh->m_alloc_prop = std::make_shared<FieldAllocProp>(
      parent->get_alloc_properties().subview(idim, k_beg, k_end));

  // A slice of constant data is constant (and already synced, since the parent was)
  if (parent->is_constant()) {
    fh->set_constant();
  }

  return fh;
}

std::shared_ptr<FieldHeader>
FieldHeader::broadcast (const FieldLayout& tgt)
{
  EKAT_REQUIRE_MSG (not is_broadcast(),
      "Error! Cannot broadcast a field that is already a broadcast.\n");

  const auto& src = m_identifier.get_layout();
  auto dim_map = src.broadcast_map(tgt);
  EKAT_REQUIRE_MSG (dim_map.has_value(),
      "Error! Cannot broadcast to the provided target layout.\n"
      " - src field name: " + m_identifier.name() + "\n"
      " - src layout: " + src.to_string() + "\n"
      " - tgt layout: " + tgt.to_string() + "\n");

  auto fh = std::make_shared<FieldHeader>(m_identifier.clone().reset_layout(tgt));

  // Same tracking as the source: a broadcast is just a different view of the same data
  fh->m_tracking = m_tracking;

  // The alloc props bcast will simply be marked as non-contiguous and NOT LayoutRight-compatible
  fh->m_alloc_prop = std::make_shared<FieldAllocProp>(m_alloc_prop->broadcast(tgt));


  return fh;
}

} // namespace scream
